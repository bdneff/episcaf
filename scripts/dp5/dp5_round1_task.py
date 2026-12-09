#!/usr/bin/env python3
"""Execute one DP5 Round-1 RFD4 backbone-generation + clash-filtering task on Gemini.

Wave-capped, resumable worker (1 GPU per task, zero MSA required):
  1. Loads the cached RCSB structure (`<pdb>.cif.gz`) and validates epitope coordinates.
  2. Sets up the clash pre-filter before running any GPU work:
       - `AF` rows (`mAb_scaffolding`, `mAb_scaffolding_dropIslands`): detects the focal Fab
         (`RFD4_pipeline_description.pdf` §1.4) and counts clashing scaffold residues with the
         1.5 A antigen-occupancy shadow and 2.5 A overlap guard (Lean gate `<= 1`).
       - `AOM` rows (`mAb_epitope_mapping`, `polyclonal_responses`): frames the epitope against
         the vendored 1,029-complex antibody-occupancy map (leave-one-PDB-out) and computes
         `s_p1_free` (gate `<= 7.0`).
  3. Reuses any completed `rfd4/round_1_wave_<w>` directories already on disk, then runs
     `rfd4-generate` waves (`--wave-size 200` default, adaptive via `campaign.wave_size`) until
     `--target-survivors` clash-passing backbones are banked or `--max-generated` (1,000) is hit.
  4. Dual-saves:
       - Native RFD4 `*_generated.cif` files under `rfd4/round_1_wave_<w>/...`
       - `tamarind.R` Appendix-A files under `tamarind_round1/`:
           * `config_epitope_scaffold_0_model_<k>.pdb` (chain A, residues 1..103)
           * `rfd4_designs.csv` (`k,design_id,sequence,motif_residue_map`)
           * `backbone_clash_filter.csv`
       - `af2_selection_R1.csv` + `af2_round1_candidates.fasta` + atomic `_DONE.json`.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from configs.paths import DP5_RFD4_DIR  # noqa: E402
from episcaf_analysis.aomclash import score as aom_score  # noqa: E402
from episcaf_service.rfd4 import campaign, clash, generate, topology  # noqa: E402
from episcaf_service.rfd4 import read as rfd4_read  # noqa: E402
from episcaf_service.rfd4.config import DEFAULT, PROTEIN_LENGTH  # noqa: E402
from scripts.dp5.manifest import is_task_complete  # noqa: E402
from scripts.dp5.prefetch_structures import find_cached_structure  # noqa: E402
from scripts.dp5.structure_io import (  # noqa: E402
    ValidatedDesign,
    build_aom_target,
    detect_focal_antibody_chains,
    parse_dp5_epitope,
    read_native_structure,
    resolve_epitope_residues,
    validate_and_extract_design,
    write_appendix_a_pdb,
    write_compact_motif_pdb,
)


@dataclass
class ScoredBackbone:
    k: int
    design_id: str
    wave: int
    cif_path: Path
    validated: ValidatedDesign
    clash_method: str
    clash_score: float
    af_clashes_shadow: int | None
    af_clashes_strict: int | None
    aom_s_p1_free: float | None
    aom_r_sum_free: float | None
    passes_prefilter: bool


def _atomic_write_json(path: Path, payload: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def _default_generator(spec_path: Path, wave_out: Path, n_designs: int,
                       rfd4_cmd: tuple[str, ...], hf_ckpt: str) -> None:
    argv = list(rfd4_cmd) + generate.generate_argv(
        str(spec_path), str(wave_out), n_designs, hf_ckpt=hf_ckpt,
    )[1:]
    subprocess.run(argv, check=True)


def run_one_task(
    task: dict,
    ws_dir: str | Path,
    *,
    structures_dir: str | Path | None = None,
    target_survivors: int = 200,
    wave_size_base: int = 200,
    max_generated: int = 1000,
    af_cutoff: int = 1,
    aom_cutoff: float = 7.0,
    rfd4_cmd: tuple[str, ...] = ("rfd4-generate",),
    hf_ckpt: str = "nvidia/RFD4-Proteina",
    aom_map_path: str = aom_score.DEFAULT_MAP,
    walltime_seconds: int = 12600,
    min_wave_margin_seconds: int = 1500,
    generator_fn=None,
    ensure_cif_fn=None,
) -> dict:
    """Run (or resume) Round-1 generation + clash filtering for `task`. Returns `_DONE.json` dict."""
    t0 = time.monotonic()
    ws = Path(ws_dir)
    sdir = Path(structures_dir) if structures_dir else (ws / "structures")
    task_key = task["task_key"]
    pdb_id = task["pdb_id"].lower()
    epitope = task["epitope"]
    clash_method = task["clash_filter"].upper()

    run_dir = ws / "runs" / task_key
    run_dir.mkdir(parents=True, exist_ok=True)

    already_done, prev_receipt = is_task_complete(run_dir, target_survivors, max_generated)
    if already_done and prev_receipt is not None:
        print(
            f"[dp5-task] {task_key} already satisfied "
            f"(generated={prev_receipt.get('n_generated_valid')}, "
            f"passed={prev_receipt.get('n_passed_prefilter')}); skipping."
        )
        return prev_receipt

    spath = find_cached_structure(sdir, pdb_id)
    if spath is None:
        raise FileNotFoundError(
            f"cached structure for {pdb_id!r} not found in {sdir}; run prefetch_structures.py first"
        )

    struct = read_native_structure(spath)
    islands = parse_dp5_epitope(epitope)
    epitope_residues, per_island_residues = resolve_epitope_residues(struct, islands)
    native_epitope_bb = struct.epitope_backbone_xyz(epitope_residues)

    antibody_chains: tuple[str, ...] = ()
    antibody_xyz = np.empty((0, 3), dtype=float)
    antigen_xyz = np.empty((0, 3), dtype=float)
    aom_target = None

    if clash_method == "AF":
        antibody_chains = detect_focal_antibody_chains(struct, islands, epitope_residues)
        if not antibody_chains:
            raise RuntimeError(
                f"AF clash filter requested for {pdb_id} ({epitope}), "
                f"but no focal antibody chain detected within 4.5 A"
            )
        antibody_xyz = struct.heavy_xyz(antibody_chains)
        antigen_xyz = struct.heavy_xyz([c for c in struct.chains if c not in set(antibody_chains)])
    elif clash_method == "AOM":
        aom_target = build_aom_target(
            struct, islands, per_island_residues, pdb_id=pdb_id, aom_map_path=aom_map_path,
        )
        if aom_target is None:
            raise RuntimeError(
                f"AOMclash frame undefined for {pdb_id} ({epitope}); check local antigen context"
            )
    else:
        raise ValueError(f"unsupported clash_filter {clash_method!r}")

    # Build compact single-chain motif input + RFD4 spec.yaml
    compact_pdb = run_dir / "compact_antigen.pdb"
    compact_islands = write_compact_motif_pdb(
        struct, islands, per_island_residues, compact_pdb, gap=DEFAULT.generation.compact_gap,
    )
    _ensure_cif = ensure_cif_fn or generate.ensure_cif
    antigen_cif = _ensure_cif(str(compact_pdb), run_dir)
    spec = generate.condition_spec(
        str(antigen_cif), compact_islands, DEFAULT.generation, protein_length=PROTEIN_LENGTH,
    )
    spec_path = run_dir / "spec.yaml"
    generate.write_spec(spec, spec_path)

    _atomic_write_json(run_dir / "task_meta.json", {
        "task": task,
        "structure_path": str(spath),
        "antibody_chains_detected": list(antibody_chains),
        "n_epitope_residues": len(epitope_residues),
        "target_survivors": target_survivors,
        "wave_size_base": wave_size_base,
        "max_generated": max_generated,
        "af_cutoff": af_cutoff,
        "aom_cutoff": aom_cutoff,
    })

    gen_root = run_dir / "rfd4"
    gen_root.mkdir(parents=True, exist_ok=True)

    scored_pool: list[ScoredBackbone] = []
    dropped_records: list[dict] = []
    raw_cif_count = 0

    def _ingest_wave(wave_idx: int, wave_dir: Path) -> tuple[int, int]:
        nonlocal raw_cif_count
        cifs = sorted(wave_dir.glob("inference_samples/*/*_generated.cif"))
        if not cifs:
            cifs = sorted(wave_dir.rglob("*_generated.cif"))
        w_valid = 0
        w_pass = 0
        for cif_path in cifs:
            raw_cif_count += 1
            try:
                design = rfd4_read.read_rfd4_cif(str(cif_path))
                vdes = validate_and_extract_design(
                    design, struct, islands, per_island_residues, epitope_residues,
                    protein_length=PROTEIN_LENGTH,
                )
            except Exception as exc:
                dropped_records.append({
                    "wave": wave_idx,
                    "cif_relpath": str(cif_path.relative_to(run_dir)),
                    "reason": f"{type(exc).__name__}: {exc}",
                })
                continue

            k_idx = len(scored_pool) + 1
            design_id = f"r1_w{wave_idx}_m{k_idx}"

            if clash_method == "AF":
                scaf_xyz, scaf_resid = design.heavy_xyz_with_resid(design.scaffold_seq_ids)
                sh_cnt, st_cnt = clash.count_clashing_residues(
                    vdes.design_epitope_bb, native_epitope_bb,
                    scaf_xyz, scaf_resid, antibody_xyz, antigen_xyz, DEFAULT.clash,
                )
                cscore = float(sh_cnt)
                passed = sh_cnt <= af_cutoff
                af_sh, af_st = int(sh_cnt), int(st_cnt)
                aom_sp1 = aom_rsum = None
            else:
                feat = aom_score.score_design(
                    aom_target, vdes.aom_atoms, vdes.epitope_positions_1based,
                    segs=vdes.scaffold_segments,
                )
                if feat is None:
                    dropped_records.append({
                        "wave": wave_idx,
                        "cif_relpath": str(cif_path.relative_to(run_dir)),
                        "reason": "AOMclash feature extraction returned None",
                    })
                    continue
                aom_sp1 = round(float(feat["s_p1_free"]), 4)
                aom_rsum = round(float(feat["r_sum_free"]), 4)
                cscore = aom_sp1
                passed = aom_sp1 <= aom_cutoff
                af_sh = af_st = None

            scored_pool.append(ScoredBackbone(
                k=k_idx,
                design_id=design_id,
                wave=wave_idx,
                cif_path=cif_path,
                validated=vdes,
                clash_method=clash_method,
                clash_score=cscore,
                af_clashes_shadow=af_sh,
                af_clashes_strict=af_st,
                aom_s_p1_free=aom_sp1,
                aom_r_sum_free=aom_rsum,
                passes_prefilter=passed,
            ))
            w_valid += 1
            if passed:
                w_pass += 1
        return w_valid, w_pass

    # 1. Resume from any completed wave directories already on disk
    existing_waves: list[tuple[int, Path]] = []
    for child in gen_root.iterdir():
        m = re.fullmatch(r"round_1_wave_(\d+)", child.name)
        if m and child.is_dir():
            existing_waves.append((int(m.group(1)), child))
    existing_waves.sort(key=lambda t: t[0])

    next_wave_idx = 0
    for w_idx, w_dir in existing_waves:
        if (w_dir / "_WAVE_DONE.json").is_file() and w_idx == next_wave_idx:
            wv, wp = _ingest_wave(w_idx, w_dir)
            print(f"[dp5-task] {task_key} resumed wave {w_idx} from disk (valid={wv}, passed={wp})")
            next_wave_idx = w_idx + 1
        else:
            # Wipe incomplete partial wave directory from an interrupted job
            shutil.rmtree(w_dir, ignore_errors=True)

    # 2. Run new generation waves until target_survivors or max_generated
    _gen_fn = generator_fn or (
        lambda sp, wo, nb: _default_generator(sp, wo, nb, rfd4_cmd=rfd4_cmd, hf_ckpt=hf_ckpt)
    )
    timed_out_early = False
    wave_idx = next_wave_idx

    while True:
        n_passed_so_far = sum(1 for s in scored_pool if s.passes_prefilter)
        n_generated_so_far = raw_cif_count
        want_total = campaign.wave_size(
            target_n=target_survivors,
            n_passed=n_passed_so_far,
            n_generated=n_generated_so_far,
            designs_per_job=min(wave_size_base, max_generated),
            max_tries=max_generated,
        )
        if want_total <= 0:
            break
        batch_n = min(want_total, wave_size_base, max_generated - n_generated_so_far)
        if batch_n <= 0:
            break

        elapsed = time.monotonic() - t0
        if walltime_seconds > 0 and (walltime_seconds - elapsed) < min_wave_margin_seconds and wave_idx > 0:
            print(
                f"[dp5-task] {task_key} stopping cleanly before wave {wave_idx} "
                f"(remaining walltime {walltime_seconds - elapsed:.0f}s < {min_wave_margin_seconds}s); "
                f"re-submit to resume."
            )
            timed_out_early = True
            break

        wave_dir = gen_root / f"round_1_wave_{wave_idx}"
        if wave_dir.exists():
            shutil.rmtree(wave_dir)
        wave_dir.mkdir(parents=True, exist_ok=True)

        w_t0 = time.monotonic()
        print(
            f"[dp5-task] {task_key} launching wave {wave_idx} (n={batch_n}; "
            f"so far generated={n_generated_so_far}, passed={n_passed_so_far}/{target_survivors})"
        )
        _gen_fn(spec_path, wave_dir, batch_n)
        w_sec = round(time.monotonic() - w_t0, 2)

        wv, wp = _ingest_wave(wave_idx, wave_dir)
        _atomic_write_json(wave_dir / "_WAVE_DONE.json", {
            "wave": wave_idx,
            "requested": batch_n,
            "valid": wv,
            "passed": wp,
            "elapsed_seconds": w_sec,
        })
        _atomic_write_json(run_dir / "_PROGRESS.json", {
            "task_key": task_key,
            "waves_completed": wave_idx + 1,
            "n_generated_raw": raw_cif_count,
            "n_generated_valid": len(scored_pool),
            "n_dropped_invalid": len(dropped_records),
            "n_passed_prefilter": sum(1 for s in scored_pool if s.passes_prefilter),
            "updated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        })
        wave_idx += 1

    # 3. Rank survivors and export dual format (native CIFs kept in place + tamarind.R Appendix A)
    passers = [s for s in scored_pool if s.passes_prefilter]
    if clash_method == "AF":
        passers_sorted = sorted(
            passers,
            key=lambda s: (s.af_clashes_shadow, s.af_clashes_strict, s.k),
        )
    else:
        passers_sorted = sorted(
            passers,
            key=lambda s: (s.aom_s_p1_free, s.aom_r_sum_free, s.k),
        )
    selected = passers_sorted[:target_survivors]
    selected_ids = {s.design_id for s in selected}

    tam_dir = run_dir / "tamarind_round1"
    tam_dir.mkdir(parents=True, exist_ok=True)

    rfd4_designs_rows: list[dict] = []
    clash_filter_rows: list[dict] = []

    for s in scored_pool:
        pdb_name = f"config_epitope_scaffold_0_model_{s.k}.pdb"
        pdb_out = tam_dir / pdb_name
        if not pdb_out.is_file():
            write_appendix_a_pdb(s.validated.design, pdb_out)

        cif_rel = str(s.cif_path.relative_to(run_dir))
        pdb_rel = f"tamarind_round1/{pdb_name}"

        rfd4_designs_rows.append({
            "k": s.k,
            "design_id": s.design_id,
            "sequence": s.validated.sequence,
            "motif_residue_map": s.validated.motif_residue_map,
        })
        clash_filter_rows.append({
            "k": s.k,
            "design_id": s.design_id,
            "wave": s.wave,
            "cif_relpath": cif_rel,
            "pdb_relpath": pdb_rel,
            "sequence": s.validated.sequence,
            "motif_residue_map": s.validated.motif_residue_map,
            "epitope_positions": s.validated.epitope_spans_1based,
            "clash_method": s.clash_method,
            "clash_score": s.clash_score,
            "af_clashes_shadow": ("" if s.af_clashes_shadow is None else s.af_clashes_shadow),
            "af_clashes_strict": ("" if s.af_clashes_strict is None else s.af_clashes_strict),
            "aom_s_p1_free": ("" if s.aom_s_p1_free is None else s.aom_s_p1_free),
            "aom_r_sum_free": ("" if s.aom_r_sum_free is None else s.aom_r_sum_free),
            "passes_prefilter": s.passes_prefilter,
            "selected_for_af2": (s.design_id in selected_ids),
        })

    _write_csv_atomic(
        tam_dir / "rfd4_designs.csv",
        ["k", "design_id", "sequence", "motif_residue_map"],
        rfd4_designs_rows,
    )
    _write_csv_atomic(
        tam_dir / "backbone_clash_filter.csv",
        [
            "k", "design_id", "wave", "cif_relpath", "pdb_relpath", "sequence",
            "motif_residue_map", "epitope_positions", "clash_method", "clash_score",
            "af_clashes_shadow", "af_clashes_strict", "aom_s_p1_free", "aom_r_sum_free",
            "passes_prefilter", "selected_for_af2",
        ],
        clash_filter_rows,
    )

    if dropped_records:
        _write_csv_atomic(
            run_dir / "dropped_designs.csv",
            ["wave", "cif_relpath", "reason"],
            dropped_records,
        )

    sel_rows = [
        {
            "design_id": s.design_id,
            "k": s.k,
            "round": 1,
            "job_type": "denovo",
            "parent_id": "",
            "partial_t": "",
            "backbone_clashes": s.clash_score,
            "passed_prefilter": s.passes_prefilter,
            "sequence": s.validated.sequence,
            "motif_residue_map": s.validated.motif_residue_map,
            "cif_relpath": str(s.cif_path.relative_to(run_dir)),
            "pdb_relpath": f"tamarind_round1/config_epitope_scaffold_0_model_{s.k}.pdb",
        }
        for s in selected
    ]
    _write_csv_atomic(
        run_dir / "af2_selection_R1.csv",
        [
            "design_id", "k", "round", "job_type", "parent_id", "partial_t",
            "backbone_clashes", "passed_prefilter", "sequence", "motif_residue_map",
            "cif_relpath", "pdb_relpath",
        ],
        sel_rows,
    )

    fasta_tmp = run_dir / "af2_round1_candidates.fasta.tmp"
    fasta_lines = [f">{s.design_id}\n{s.validated.sequence}" for s in selected]
    fasta_tmp.write_text(("\n".join(fasta_lines) + "\n") if fasta_lines else "", encoding="utf-8")
    os.replace(fasta_tmp, run_dir / "af2_round1_candidates.fasta")

    total_sec = round(time.monotonic() - t0, 2)
    summary_payload = {
        "task_key": task_key,
        "pdb_id": pdb_id,
        "epitope": epitope,
        "clash_filter": clash_method,
        "primary_category": task.get("primary_category", ""),
        "categories": task.get("categories", []),
        "antibody_chains_detected": list(antibody_chains),
        "waves_completed": wave_idx,
        "n_generated": raw_cif_count,
        "n_generated_valid": len(scored_pool),
        "n_dropped_invalid": len(dropped_records),
        "n_passed_prefilter": len(passers),
        "n_selected_for_af2": len(selected),
        "survival_rate": round(len(passers) / len(scored_pool), 4) if scored_pool else 0.0,
        "target_survivors": target_survivors,
        "max_generated": max_generated,
        "af_cutoff": af_cutoff,
        "aom_cutoff": aom_cutoff,
        "elapsed_seconds": total_sec,
        "completed_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }

    if timed_out_early:
        _atomic_write_json(run_dir / "_PARTIAL_TIMEOUT.json", summary_payload)
        raise SystemExit(75)  # EX_TEMPFAIL: signals incomplete due to walltime margin

    _atomic_write_json(run_dir / "_DONE.json", summary_payload)
    print(
        f"[dp5-task] DONE {task_key}: waves={wave_idx}, valid={len(scored_pool)}/{raw_cif_count}, "
        f"passed={len(passers)}, selected_for_af2={len(selected)} ({total_sec:.1f}s)"
    )
    return summary_payload


def _write_csv_atomic(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, path)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--batch-json", default=os.environ.get("DP5_BATCH_MANIFEST", ""),
                    help="Batch JSON from manifest.py")
    ap.add_argument("--index", type=int,
                    default=(int(os.environ["SLURM_ARRAY_TASK_ID"])
                             if "SLURM_ARRAY_TASK_ID" in os.environ else None),
                    help="0-based index into batch JSON tasks (defaults to $SLURM_ARRAY_TASK_ID)")
    ap.add_argument("--manifest-json", default="", help="Full manifest.json (when using --task-key)")
    ap.add_argument("--task-key", default="", help="Specific task_key to execute")
    ap.add_argument("--ws-dir", default=os.environ.get("DP5_WS_DIR", str(DP5_RFD4_DIR)))
    ap.add_argument("--structures-dir", default=os.environ.get("DP5_STRUCTURES_DIR", ""))
    ap.add_argument("--target-survivors", type=int,
                    default=int(os.environ.get("DP5_TARGET_SURVIVORS", "200")))
    ap.add_argument("--wave-size", type=int,
                    default=int(os.environ.get("DP5_WAVE_SIZE", "200")))
    ap.add_argument("--max-generated", type=int,
                    default=int(os.environ.get("DP5_MAX_GENERATED", "1000")))
    ap.add_argument("--af-cutoff", type=int,
                    default=int(os.environ.get("DP5_AF_CUTOFF", "1")))
    ap.add_argument("--aom-cutoff", type=float,
                    default=float(os.environ.get("DP5_AOM_CUTOFF", "7.0")))
    ap.add_argument("--rfd4-cmd", default=os.environ.get("EPISCAF_RFD4_CMD", "rfd4-generate"))
    ap.add_argument("--hf-ckpt", default=os.environ.get("DP5_HF_CKPT", "nvidia/RFD4-Proteina"))
    ap.add_argument("--aom-map", default=aom_score.DEFAULT_MAP)
    ap.add_argument("--walltime-seconds", type=int,
                    default=int(os.environ.get("DP5_WALLTIME_SECONDS", "12600")))
    args = ap.parse_args(argv)

    if args.task_key:
        mpath = Path(args.manifest_json) if args.manifest_json else (Path(args.ws_dir) / "manifest.json")
        payload = json.loads(mpath.read_text(encoding="utf-8"))
        matches = [t for t in payload["tasks"] if t["task_key"] == args.task_key]
        if not matches:
            raise SystemExit(f"task_key {args.task_key!r} not found in {mpath}")
        task = matches[0]
    else:
        if not args.batch_json or args.index is None:
            raise SystemExit("provide either (--batch-json + --index) or --task-key")
        payload = json.loads(Path(args.batch_json).read_text(encoding="utf-8"))
        tasks = payload["tasks"]
        if not (0 <= args.index < len(tasks)):
            raise SystemExit(f"index {args.index} out of range for {len(tasks)} tasks in {args.batch_json}")
        task = tasks[args.index]

    run_one_task(
        task,
        args.ws_dir,
        structures_dir=(args.structures_dir or None),
        target_survivors=args.target_survivors,
        wave_size_base=args.wave_size,
        max_generated=args.max_generated,
        af_cutoff=args.af_cutoff,
        aom_cutoff=args.aom_cutoff,
        rfd4_cmd=tuple(shlex.split(args.rfd4_cmd)),
        hf_ckpt=args.hf_ckpt,
        aom_map_path=args.aom_map,
        walltime_seconds=args.walltime_seconds,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
