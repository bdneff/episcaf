"""Campaign orchestration: antigen + epitope -> RFD4 scaffolds -> clash filter -> AF2 -> composite
-> ranked results, over John's seeded partial-diffusion round loop (§2.3). Chains the tested
primitives (generate, read, clash, fold, score, rounds). Round 1 is de-novo (§2.2); later rounds
re-noise the best designs with partial diffusion (epitope held in place) until `success_designs`
pass or `max_rounds` (§1.3). The seed/stop/dedupe decisions are the tested rfd4/rounds.py functions.

evaluate_design() is pure (structures in, metrics out) and unit-tested. run_campaign() adds the
subprocess calls to rfd4-generate and the structure-prediction step, which only run on Gemini; the
round loop itself is CPU-tested with those seams faked (tests/test_rfd4_round_loop.py), and the
partial-diffusion generate call (generate.partial_diffusion_argv) is validated on a Gemini A100
(gcloud/rfd4_partial_smoke.sbatch).

Residue-numbering note (validate on first real run): the design CIF is 0-indexed (label_seq_id);
ColabFold PDBs are 1-indexed, so af2_resnum = design_seq_id + af2_offset (default 1). Native residues
come from the design's own src->native map.
"""
from __future__ import annotations

import csv
import json
import logging
import math
import random
import subprocess
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numpy as np

from episcaf_service.rfd4 import clash, fold, generate, geom, read, rounds, score, slurm, timing, topology, viewer
from episcaf_service.rfd4.config import DEFAULT, EngineConfig, get_preset

logger = logging.getLogger(__name__)


def epitope_native_residues(epitope) -> list:
    """Ordered [(chain, resnum)] the epitope string names, matching RFD4's src label order."""
    out = []
    for isl in topology.parse_islands(epitope) if isinstance(epitope, str) else epitope:
        out.extend((isl.chain, r) for r in range(isl.start, isl.end + 1))
    return out


def _src_to_native(design: "read.RFD4Design", epitope_native: list) -> dict:
    """Map RFD4's (possibly renumbered) src residue numbers -> the real native (chain, resnum).
    atomworks may renumber the epitope on PDB->CIF; the src residues sorted still correspond to the
    epitope residues in input order, so zip them."""
    src_sorted = sorted({rn for _ch, rn in design.native_of.values()})
    return {src: epitope_native[i] for i, src in enumerate(src_sorted) if i < len(epitope_native)}


@dataclass
class DesignResult:
    design_id: str
    sequence: str
    epitope_rmsd: float
    overall_rmsd: float
    overall_pae: float
    af_clashes: int
    af_clashes_strict: int
    composite: float
    backbone_clashes: int
    model_pdb: str
    aom_clashes: float | None = None   # predicted shadow clashes (AOMclash); None when an antibody is used
    aom_s_p1_free: float | None = None # raw AOMclash occupancy sum; None when an antibody is used
    # --- lineage (John Appendix A final_results.csv + §2.3) ---
    round: int = 1                  # round that produced this design (1 = de-novo; >1 = seeded)
    job_type: str = "denovo"        # "denovo" | "partial" (partial-diffusion child)
    parent_id: str = ""             # the seed design_id a child was re-noised from ("" for de-novo)
    partial_t: float = None         # the child's partial-diffusion noise fraction (None for de-novo)
    ca: "np.ndarray" = None         # full-chain CA in the shared native epitope frame (seed/dedupe; not a CSV col)


def _paired_epitope_backbone(design: read.RFD4Design, native: read.Structure, epitope_native: list):
    """design & native epitope backbones paired atom-for-atom (N,CA,C,O per residue), + the seq_ids
    used. `epitope_native` is the ordered [(chain, resnum)] from the epitope string, used to remap
    RFD4's (possibly renumbered) src residues onto the real native structure."""
    remap = _src_to_native(design, epitope_native)
    dbb, nbb, used = [], [], []
    for s in sorted(design.epitope_seq_ids):
        if s not in design.native_of:
            continue
        _ch, src_rn = design.native_of[s]
        if src_rn not in remap:
            continue
        nchain, nresnum = remap[src_rn]
        d = design.backbone_xyz([s])
        n = native.backbone_xyz(nchain, [nresnum])
        if d.shape == (4, 3) and n.shape == (4, 3):
            dbb.append(d)
            nbb.append(n)
            used.append(s)
    if not used:
        return np.empty((0, 3)), np.empty((0, 3)), []
    return np.vstack(dbb), np.vstack(nbb), used


def backbone_prefilter_clashes(design: read.RFD4Design, native: read.Structure,
                               antibody_chains, epitope_native: list, cfg: EngineConfig = DEFAULT) -> int:
    """Clash count on the RFD4 backbone (pre-AF2), aligning the design epitope onto the native."""
    dbb, nbb, _ = _paired_epitope_backbone(design, native, epitope_native)
    if len(dbb) == 0:
        return 0
    scaffold_xyz, scaffold_resid = design.heavy_xyz_with_resid(design.scaffold_seq_ids)
    antibody = native.heavy_xyz(antibody_chains) if antibody_chains else np.empty((0, 3))
    antigen = native.heavy_xyz([c for c in {a.chain for a in native.atoms} if c not in set(antibody_chains or ())])
    shadow, _strict = clash.count_clashing_residues(dbb, nbb, scaffold_xyz, scaffold_resid,
                                                    antibody, antigen, cfg.clash)
    return shadow


def _ca_native_frame_from_bb(epi_bb_mobile: np.ndarray, epi_bb_native: np.ndarray,
                             full_ca: np.ndarray):
    """Put a design's full-chain CA into the shared native epitope frame, using the same epitope-backbone
    Kabsch alignment the clash filter uses. This is the frame rounds.select_seeds/dedupe_children compare
    CA in (position-wise, §2.3). Returns None when the alignment can't be formed."""
    if len(epi_bb_mobile) == 0 or epi_bb_mobile.shape != epi_bb_native.shape or len(full_ca) == 0:
        return None
    rot, rc, mc = geom.kabsch(epi_bb_native, epi_bb_mobile)
    return geom.apply_transform(full_ca, rot, rc, mc)


def design_ca_native_frame(design: read.RFD4Design, native: read.Structure, epitope_native: list):
    """The RFD4 backbone's CA in the native epitope frame (pre-AF2; used to dedupe children, §2.3)."""
    dbb, nbb, _ = _paired_epitope_backbone(design, native, epitope_native)
    return _ca_native_frame_from_bb(dbb, nbb, design.ca_xyz())


def af2_ca_native_frame(design: read.RFD4Design, native: read.Structure, af2_struct: read.Structure,
                        epitope_native: list, af2_chain: str = "A"):
    """The AF2 model's full-chain CA in the native epitope frame (for seed selection across rounds,
    §2.3). Pairs AF2 residues to the design by ordinal position, exactly as evaluate_design does, so
    this is correct whatever the AF2/design numbering."""
    _dbb, nbb, used = _paired_epitope_backbone(design, native, epitope_native)
    af2_resnums = sorted({a.seq_id for a in af2_struct.atoms if a.chain == af2_chain})
    ordinal = {sid: i for i, sid in enumerate(design.seq_ids)}
    rows = [af2_resnums[ordinal[s]] for s in used if s in ordinal and ordinal[s] < len(af2_resnums)]
    af2_epi_bb = af2_struct.backbone_xyz(af2_chain, rows)
    return _ca_native_frame_from_bb(af2_epi_bb, nbb, af2_struct.ca_xyz([af2_chain]))


def evaluate_design(design: read.RFD4Design, native: read.Structure, af2_struct: read.Structure,
                    mean_pae: float, antibody_chains, epitope_native: list, cfg: EngineConfig = DEFAULT,
                    af2_chain: str = "A") -> dict:
    """The four metrics + composite for one AF2-folded design. Pure (no I/O).

    The AF2 model and the design fold the SAME residue sequence, so pair them by ordinal position
    (i-th residue <-> i-th residue) rather than residue-number arithmetic -- correct whether the
    design CIF is 0- or 1-indexed and whatever the AF2 numbering is."""
    _dbb, nbb, used = _paired_epitope_backbone(design, native, epitope_native)
    af2_resnums = sorted({a.seq_id for a in af2_struct.atoms if a.chain == af2_chain})
    ordinal = {sid: i for i, sid in enumerate(design.seq_ids)}

    def af2_res(sid):
        i = ordinal.get(sid)
        return af2_resnums[i] if i is not None and i < len(af2_resnums) else None

    af2_epi_bb = af2_struct.backbone_xyz(af2_chain, [r for r in (af2_res(s) for s in used) if r is not None])
    epitope_rmsd = score.epitope_backbone_rmsd(af2_epi_bb, nbb) if len(nbb) and af2_epi_bb.shape == nbb.shape else float("nan")
    overall_rmsd = score.overall_ca_rmsd(af2_struct.ca_xyz([af2_chain]), design.ca_xyz())

    # clash on the AF2 model: align its epitope backbone onto native, test scaffold heavy vs antibody
    scaffold_af2 = {r for r in (af2_res(s) for s in design.scaffold_seq_ids) if r is not None}
    sc_atoms = [a for a in af2_struct.atoms if a.chain == af2_chain and a.seq_id in scaffold_af2
                and a.element.upper() != "H"]
    sc_xyz = np.array([a.xyz for a in sc_atoms], float) if sc_atoms else np.empty((0, 3))
    sc_resid = np.array([a.seq_id for a in sc_atoms])
    antibody = native.heavy_xyz(antibody_chains) if antibody_chains else np.empty((0, 3))
    antigen = native.heavy_xyz([c for c in {a.chain for a in native.atoms} if c not in set(antibody_chains or ())])
    af_clashes, af_clashes_strict = clash.count_clashing_residues(af2_epi_bb, nbb, sc_xyz, sc_resid,
                                                                  antibody, antigen, cfg.clash)

    comp = score.composite(
        af_clashes, epitope_rmsd, overall_rmsd, mean_pae,
        cfg.composite, clash_method=cfg.clash.clash_method,
    )
    return {"epitope_rmsd": epitope_rmsd, "overall_rmsd": overall_rmsd, "overall_pae": mean_pae,
            "af_clashes": af_clashes, "af_clashes_strict": af_clashes_strict, "composite": comp}


_CSV_COLS = ["design_id", "sequence", "epitope_rmsd", "overall_rmsd", "overall_pae",
             "af_clashes", "af_clashes_strict", "composite", "backbone_clashes",
             "aom_clashes", "aom_s_p1_free", "round", "job_type", "parent_id", "partial_t"]


def write_results(out_dir: Path, results: list[DesignResult]):
    ranked = sorted(results, key=lambda r: (r.composite is None, -(r.composite or -1e9)))
    csv_path = out_dir / "final_results.csv"
    with csv_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=_CSV_COLS)
        w.writeheader()
        for r in ranked:
            w.writerow({c: getattr(r, c) for c in _CSV_COLS})
    with ZipFile(out_dir / "designs.zip", "w", compression=ZIP_DEFLATED) as z:
        z.write(csv_path, "final_results.csv")
        for extra in ("timings.json", "campaign.json",    # ship the benchmark breakdown in the bundle
                      "final_summary.csv", "rounds_summary.csv"):   # per-epitope + per-round (Fig-1 panel inputs)
            if (out_dir / extra).is_file():
                z.write(out_dir / extra, extra)
        nat = out_dir / "viewer" / "native.pdb"            # shared native overlay (antigen [+antibody])
        if nat.is_file():                                  # one per run; the viewer reads it for every design
            z.write(nat, "viewer/native.pdb")
        for r in ranked:
            if r.model_pdb and Path(r.model_pdb).is_file():
                z.write(r.model_pdb, f"designs/{r.design_id}.pdb")
            for ext in ("pdb", "json"):                # per-design viewer assets (if emitted)
                vf = out_dir / "viewer" / f"{r.design_id}.{ext}"
                if vf.is_file():
                    z.write(vf, f"viewer/{r.design_id}.{ext}")
    return csv_path, ranked


@dataclass
class Candidate:
    """One RFD4 backbone before the structure-prediction step: its id, the parsed design, its
    backbone clash count, and whether it cleared the pre-filter."""
    design_id: str
    design: "read.RFD4Design"
    backbone_clashes: int
    passes: bool
    # --- lineage + geometry for the round loop (phase 3) ---
    round: int = 1                  # round that generated this backbone (1 = de-novo; >1 = seeded)
    cif_path: str = ""              # the generated CIF this backbone came from (re-noised for children)
    job_type: str = "denovo"        # "denovo" | "partial"
    parent_id: str = ""             # seed design_id a child was re-noised from
    partial_t: float = None         # the child's noise fraction
    ca: "np.ndarray" = None         # full-chain CA in the native epitope frame (pre-AF2 dedupe, §2.3)
    backbone_aom: float | None = None


def select_scaffolds(pool: list[Candidate], target_n: int) -> list[Candidate]:
    """Pick up to `target_n` CLASH-FREE scaffolds to carry into the structure-prediction step (AF2 —
    the expensive stage), fewest clashes first. ONLY backbones that pass the clash gate are folded: a
    clashing backbone is a wasted fold, so we never pad up to N with failing ones (Brandon). Heavy
    over-generation (`max_generation_tries`) is what keeps enough passers available. Returns fewer than
    N — possibly 0 — when fewer than N cleared the backbone gate."""
    passers = [c for c in pool if c.passes]
    return sorted(
        passers,
        key=lambda c: c.backbone_aom if c.backbone_aom is not None else float(c.backbone_clashes),
    )[:target_n]


def select_random_survivors(
    pool: list[Candidate], cap: int, rng: random.Random
) -> tuple[list[Candidate], list[Candidate]]:
    """Sample up to `cap` passing candidates without replacement; return (selected, reservoir)."""
    passers = [c for c in pool if c.passes]
    if cap <= 0:
        return [], passers
    if len(passers) <= cap:
        return passers, []
    chosen_idx = set(rng.sample(range(len(passers)), cap))
    selected = [c for i, c in enumerate(passers) if i in chosen_idx]
    remaining = [c for i, c in enumerate(passers) if i not in chosen_idx]
    return selected, remaining


def wave_size(target_n: int, n_passed: int, n_generated: int,
              designs_per_job: int, max_tries: int) -> int:
    """How many backbones to request in the next generation wave. The passer shortfall inflated by
    the survival rate seen so far (x1.2 margin), at least one job, clamped to the remaining try
    budget. Returns 0 when N passers already exist or the try budget is spent -- the loop's stop
    condition. Backbone-clashing designs don't count against N, so a low survival rate just sizes a
    bigger next wave, up to `max_tries` total (then we fold however many passers we have — AF2 never
    runs on clashing backbones)."""
    remaining = max_tries - n_generated
    want = target_n - n_passed
    if want <= 0 or remaining <= 0:
        return 0
    if n_generated == 0:
        size = target_n
    else:
        survival = max(n_passed, 1) / n_generated
        size = math.ceil(want / survival * 1.2)
    return min(max(size, designs_per_job), remaining)


def fold_selected(selected, fold_one, workers: int, gpus: list) -> list:
    """Run `fold_one(cand, gpu)` over `selected`, serially when workers<=1 (gpu=None) or concurrently
    across `workers` GPUs otherwise. Returns results in input order. Each concurrently-running task
    holds a distinct GPU id from `gpus` (or its worker index when fewer gpus than workers are known),
    returned to the pool when it finishes — so no two live folds share a GPU."""
    if workers <= 1 or len(selected) <= 1:
        return [fold_one(c, None) for c in selected]
    import concurrent.futures
    import queue as _queue
    gpu_q = _queue.Queue()
    for i in range(workers):
        gpu_q.put(gpus[i] if i < len(gpus) else str(i))
    def worker(c):
        g = gpu_q.get()
        try:
            return fold_one(c, g)
        finally:
            gpu_q.put(g)
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        return list(ex.map(worker, selected))


def _write_selection(out_dir, round_idx, selected):
    """af2_selection_R<k>.csv — which backbones were sent to the structure-prediction step this round
    and why (John §2.3: 'every decision is written to af2_selection_R<k>.csv')."""
    path = Path(out_dir) / f"af2_selection_R{round_idx}.csv"
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["design_id", "round", "job_type", "parent_id",
                                           "partial_t", "backbone_clashes", "backbone_aom",
                                           "passed_prefilter"])
        w.writeheader()
        for c in selected:
            w.writerow({"design_id": c.design_id, "round": c.round, "job_type": c.job_type,
                        "parent_id": c.parent_id, "partial_t": c.partial_t,
                        "backbone_clashes": c.backbone_clashes, "backbone_aom": c.backbone_aom,
                        "passed_prefilter": c.passes})


def _af2_epitope_positions(design: read.RFD4Design, af2_struct: read.Structure,
                           epitope_native: list, af2_chain: str = "A") -> list[int]:
    """Map `epitope_native` residues to AF2 chain residue ids in native-epitope order."""
    remap = _src_to_native(design, epitope_native)
    af2_resnums = sorted({a.seq_id for a in af2_struct.atoms if a.chain == af2_chain})
    ordinal = {sid: i for i, sid in enumerate(design.seq_ids)}
    nat_to_af2 = {}
    for s in design.epitope_seq_ids:
        if s in design.native_of and s in ordinal:
            _ch, src_rn = design.native_of[s]
            idx = ordinal[s]
            if src_rn in remap and idx < len(af2_resnums):
                nat_to_af2[remap[src_rn]] = af2_resnums[idx]
    return [nat_to_af2[nr] for nr in epitope_native if nr in nat_to_af2]


def _round_summary_row(round_idx, job_type, pool, round_results, cfg):
    """One rounds_summary.csv row (John §2.3): what this round generated, pre-filtered, scored and passed."""
    comps = [r.composite for r in round_results if r.composite is not None]
    return {"round": round_idx, "job_type": job_type, "n_generated": len(pool),
            "n_passed_prefilter": sum(1 for c in pool if c.passes), "n_scored": len(round_results),
            "n_pass": sum(1 for c in comps if c >= cfg.composite.success_composite),
            "best_composite": round(max(comps), 4) if comps else ""}


def _write_round_summary(out_dir, rows):
    cols = ["round", "job_type", "n_generated", "n_passed_prefilter", "n_scored", "n_pass", "best_composite"]
    with (Path(out_dir) / "rounds_summary.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def _root_progenitors(results) -> dict:
    """Map each design_id to its root de-novo progenitor by tracing parent_id up the lineage (a de-novo
    design is its own root). Drives 'distinct progenitors in the top 10' (John §6.2 / Figure 1)."""
    by_id = {r.design_id: r for r in results}
    root = {}
    for r in results:
        cur, seen = r.design_id, set()
        while cur in by_id and by_id[cur].parent_id and cur not in seen:
            seen.add(cur)
            cur = by_id[cur].parent_id
        root[r.design_id] = cur
    return root


def _final_summary(epitope, antibody_chains, rounds_run, results, n_generated, cfg) -> dict:
    """One per-campaign row in John's §6.2 / Appendix A final_summary.csv shape — the numbers the
    24-epitope evaluation panel (Figure 1) compares on: best composite, designs passing, median top-10
    epitope RMSD, distinct progenitors in the top 10, and estimated weighted hours."""
    scored = [r for r in results if r.composite is not None]
    ranked = sorted(scored, key=lambda r: -r.composite)
    top10 = ranked[:10]
    root = _root_progenitors(results)
    epi_top10 = [r.epitope_rmsd for r in top10
                 if r.epitope_rmsd is not None and not (isinstance(r.epitope_rmsd, float) and math.isnan(r.epitope_rmsd))]
    # weighted Tamarind-hours UNIT (John §2.4: 0.17 WH per RFD4 job, 0.034 per AF2 design) — a cost unit
    # for comparison with his table, NOT our wall-clock on Gemini.
    rfd4_jobs = math.ceil(n_generated / max(cfg.generation.designs_per_job, 1))
    top10_med = rounds.top10_median([r.composite for r in scored])
    reason = rounds.stop_reason([r.composite for r in results], rounds_run, cfg) or ""
    return {"epitope": epitope, "antibody": ",".join(antibody_chains) if antibody_chains else "",
            "rounds": rounds_run, "designs_scored": len(scored),
            "best_composite": round(ranked[0].composite, 4) if ranked else "",
            "top10_median_composite": round(top10_med, 4) if top10_med is not None else "",
            "designs_pass": sum(1 for r in scored if r.composite >= cfg.composite.success_composite),
            "median_epitope_rmsd_top10": round(float(np.median(epi_top10)), 4) if epi_top10 else "",
            "distinct_progenitors_top10": len({root[r.design_id] for r in top10}),
            "stop_reason": reason,
            "weighted_hours": round(0.17 * rfd4_jobs + 0.034 * len(scored), 1)}


def _write_final_summary(out_dir, summary):
    with (Path(out_dir) / "final_summary.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary.keys()))
        w.writeheader()
        w.writerow(summary)


def run_campaign(antigen_path: str, epitope: str, out_dir: str, *, predictor, native_path: str = None,
                 antibody_chains=(), rfd4_cmd=("rfd4-generate",), num_replicates: int = None,
                 cfg: EngineConfig = DEFAULT, recorder: "timing.Recorder" = None,
                 progress=None) -> list[DesignResult]:
    """Full single-pass run on Gemini. Writes final_results.csv + designs.zip under out_dir.

    `predictor` is a fold.StructurePredictor (AF2/ColabFold by default). A timing.Recorder times every
    stage (generation, per-design backbone prefilter, structure prediction, scoring) -> timings.json,
    so a benchmark run reports GPU-hours per task type for the parallelization work."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rec = recorder or timing.Recorder()

    def _p(label):                                          # step-aware status for the My-runs pill
        if progress:
            try:
                progress(label)
            except Exception:
                pass

    native = read.read_pdb(native_path or antigen_path)
    gen = cfg.generation
    # The user asks for `target_n` scaffolds (clamped to the UI cap). Backbone-clashing designs are
    # cheap to throw away, so they don't count against N: over-generate up to `max_tries` RFD4 designs.
    target_n = max(1, min(num_replicates or gen.target_scaffolds, gen.max_scaffolds))
    max_tries = max(target_n, gen.max_generation_tries)

    epitope_native = epitope_native_residues(epitope)      # ordered native residues for src remapping
    islands = topology.parse_islands(epitope)

    # Antibody auto-detection (John §1.4 contact fallback): no antibody chains given, but the uploaded
    # complex may contain a Fab -> detect it and score clashes against it (method=antibody). A true lone
    # antigen detects nothing -> the no-antibody path (AOMclash/zero). Keeps scored clashes consistent
    # with the viewer, and lets the growPatch avenue score accessibility when a complex is uploaded.
    if not antibody_chains:
        nat_atoms = viewer.parse_pdb(native_path or antigen_path)
        antigen_chains = list(dict.fromkeys(i.chain for i in islands))
        epi_set = set(epitope_native)
        epi_heavy = np.array([[a["x"], a["y"], a["z"]] for a in nat_atoms
                              if (a["chain"], a["resi"]) in epi_set and a["elem"].upper() != "H"], float)
        antibody_chains = tuple(viewer.detect_antibody_chains(nat_atoms, antigen_chains, epi_heavy))

    # No-antibody accessibility (AOMclash): build target when no Fab is present OR when clash_method=="aom".
    use_aom = (cfg.clash.clash_method == "aom") or (not antibody_chains)
    aom_mod = aom_target = None
    if use_aom:
        ag_chains = sorted({a.chain for a in native.atoms} - set(antibody_chains or ()))
        try:
            from episcaf_analysis.aomclash import score as aom_mod  # noqa: PLC0415
            aom_target = aom_mod.build_target(native_path or antigen_path, epitope,
                                              map_path=aom_mod.DEFAULT_MODEL, ag_chains=ag_chains)
            if aom_target is None:
                logger.warning("AOMclash target could not be framed for %s (%s)", antigen_path, epitope)
        except Exception as exc:
            logger.warning("AOMclash target build failed for %s (%s): %s", antigen_path, epitope, exc)
            aom_mod = aom_target = None

    # Feed RFD4 ONLY the epitope residues whenever the structure carries anything beyond the epitope's
    # own chain(s) — antibody, extra antigen chains, ligands. The old gate looked only at the epitope
    # (multi-chain / high resnum), so a single-chain epitope inside an antibody complex fell through to
    # the whole-complex branch and handed RFD4 the Fab; one malformed antibody atom then crashed
    # generation before the contig ever cropped (e.g. 4XAK: ILE H52 atom 'CG', which ILE doesn't have).
    # Extracting just the motif is also what John's single-chain antigen input does, so it's the more
    # comparable convention for every epitope, not only the multi-chain ones.
    structure_chains = {a["chain"] for a in viewer.parse_pdb(antigen_path)}
    compact = (gen.compact_input if gen.compact_input is not None
               else topology.needs_compact_input(islands, structure_chains=structure_chains))
    if compact:
        # multi-chain / high-resnum epitope -> feed RFD4 a single-chain, renumbered motif. Scoring still
        # uses the original native structure + epitope string (the motif map remaps by order).
        compact_islands = generate.write_compact_antigen(
            antigen_path, islands, out / "compact_antigen.pdb", gen.compact_gap)
        antigen_cif = generate.ensure_cif(str(out / "compact_antigen.pdb"), out)
        spec = generate.condition_spec(antigen_cif, compact_islands, gen)
    else:
        antigen_cif = generate.ensure_cif(antigen_path, out)   # RFD4 needs CIF; converts a PDB upload
        spec = generate.condition_spec(antigen_cif, epitope, gen)
    spec_path = out / "spec.yaml"
    generate.write_spec(spec, spec_path)
    gen_out = out / "rfd4"

    # ============================ the round loop (John §2.3) ============================
    # Round 1 is de-novo (§2.2): waves of RFD4 generation + backbone pre-filter until N clash-free
    # backbones (or the try cap), the structure-prediction step on the selected N, then score. Later
    # rounds are seeded (§2.3): re-noise the best designs with partial diffusion (epitope held in
    # place), score the children, repeat — until `success_designs` pass or `max_rounds` (§1.3). The
    # seed/stop/dedupe decisions are the tested rfd4/rounds.py primitives; this function only drives the
    # subprocess generation + the structure-prediction step around them.
    view_lock = threading.Lock()
    prog = {"folded": 0}
    prog_lock = threading.Lock()
    counter = {"n": 0}                 # global backbone id counter (unique across rounds, for AF2)
    cif_of: dict[str, str] = {}        # design_id -> its generated CIF (re-noised when it seeds, §1.2)

    def _backbone_aom_score(design: read.RFD4Design) -> float | None:
        if aom_mod is None or aom_target is None:
            return None
        try:
            remap = _src_to_native(design, epitope_native)
            ordinal = {sid: i for i, sid in enumerate(design.seq_ids)}
            nat_to_pos = {}
            for s in design.epitope_seq_ids:
                if s in design.native_of and s in ordinal:
                    _ch, src_rn = design.native_of[s]
                    if src_rn in remap:
                        nat_to_pos[remap[src_rn]] = ordinal[s] + 1
            epi_pos = [nat_to_pos[nr] for nr in epitope_native if nr in nat_to_pos]
            if len(epi_pos) != len(epitope_native):
                return None
            atoms_list = [
                (a.name, "A", ordinal[a.seq_id] + 1, float(a.xyz[0]), float(a.xyz[1]), float(a.xyz[2]))
                for a in design.atoms
                if a.seq_id in ordinal and a.element.upper() != "H"
            ]
            est, _raw = aom_mod.aomclash_predict(aom_target, atoms_list, epi_pos)
            return est
        except Exception as exc:
            logger.warning("AOMclash backbone prediction failed: %s", exc)
            return None

    def _ingest(cif_paths, round_idx, job_type, parents=None, noise=None) -> list[Candidate]:
        """Read generated CIFs -> prefiltered Candidates (clash count + native-frame CA), tagging each
        with a global id, round and lineage. `parents`/`noise` are per-cif (children) or None (de-novo)."""
        cands = []
        for i, cif in enumerate(cif_paths):
            design = read.read_rfd4_cif(str(cif))
            did = f"scaffold_{counter['n']}"
            counter["n"] += 1
            cif_of[did] = str(cif)
            with rec.stage("backbone_prefilter", did):
                if use_aom:
                    bb_aom = _backbone_aom_score(design)
                    bb_clash = 0
                    passes_pre = False
                else:
                    bb_aom = None
                    bb_clash = backbone_prefilter_clashes(design, native, antibody_chains, epitope_native, cfg)
                    passes_pre = clash.passes_backbone_prefilter(bb_clash, cfg.clash)
            cands.append(Candidate(
                did, design, bb_clash, passes_pre,
                round=round_idx, cif_path=str(cif), job_type=job_type,
                parent_id=(parents[i] if parents else ""), partial_t=(noise[i] if noise else None),
                ca=design_ca_native_frame(design, native, epitope_native),
                backbone_aom=bb_aom))
        return cands

    # The fold step is split into a GPU half (_fold_one) and a CPU half (_score_one). In-process mode
    # composes them (_fold_score); slurm mode runs _fold_one as an external array task and _score_one on
    # the controller afterward. The split is behaviour-preserving — _fold_score == _score_one∘_fold_one.
    def _fold_one(cand: Candidate, gpu=None):
        """GPU half: fold one design's sequence (the array-task unit in slurm mode) -> FoldResult.
        Records the structure_prediction timing event. Needs only the sequence + an output dir."""
        did = cand.design_id
        t0 = time.perf_counter()                            # timed by hand so the fold event carries
        fold = predictor.predict(cand.design.sequence, did, str(out / "af2"), gpu=gpu)   # the MSA/model split
        elapsed = time.perf_counter() - t0
        detail = timing.parse_colabfold_log(Path(fold.out_dir) / "log.txt") if fold.out_dir else {"log_found": False}
        if "model_seconds" in detail:                       # MSA = stage wall - model inference
            detail["msa_seconds"] = round(max(0.0, elapsed - detail["model_seconds"]), 3)
        rec.record("structure_prediction", elapsed, did, gpu=gpu, **detail)
        return fold

    def _score_one(cand: Candidate, fold) -> DesignResult:
        """CPU half: score a folded design (runs on the controller in slurm mode, after the array).
        Needs only fold.model_pdb + fold.mean_pae back from the GPU half; the rest is campaign state."""
        design, did, bb_clash = cand.design, cand.design_id, cand.backbone_clashes
        with rec.stage("scoring", did):
            af2_struct = read.read_pdb(fold.model_pdb)
            m = evaluate_design(design, native, af2_struct, fold.mean_pae, antibody_chains, epitope_native, cfg)
            ca = af2_ca_native_frame(design, native, af2_struct, epitope_native)   # seed/dedupe frame (§2.3)
        # viewer assets: AF2 model aligned onto the native epitope + native antigen/antibody (detected
        # if antibody_chains is empty). Serialised: all designs share one viewer/native.pdb.
        with view_lock:
            cfg_v = viewer.write_viewer_files(out, did, native_path or antigen_path, fold.model_pdb,
                                              epitope, antibody_chains or None)
        aom_est = aom_raw = None
        if use_aom:
            epi_pos = _af2_epitope_positions(design, af2_struct, epitope_native)
            if not epi_pos and cfg_v is not None:
                epi_pos = cfg_v.get("epitopeScaffoldOrdered") or cfg_v["epitopeScaffold"]
            if aom_target is not None and epi_pos:
                try:
                    est, raw = aom_mod.aomclash_predict(aom_target, fold.model_pdb, epi_pos)
                    aom_est = round(float(est), 4) if est is not None else None
                    aom_raw = round(float(raw), 4) if raw is not None else None
                except Exception as exc:
                    logger.warning("AOMclash prediction failed for %s: %s", did, exc)
                    aom_est = aom_raw = None
            else:
                logger.warning("AOMclash scoring skipped for %s (target=%s, epi_pos=%s)",
                               did, aom_target is not None, bool(epi_pos))
            if aom_est is not None:
                # No antibody (or V7.AOM) -> put the predicted shadow clash count into the composite
                # with the §3.5 soft gate (3.4, 0.4). af_clashes stays the antibody count.
                m = {**m, "composite": score.composite(aom_est, m["epitope_rmsd"], m["overall_rmsd"],
                                                       m["overall_pae"], cfg.composite, clash_method="aom")}
            else:
                m = {**m, "composite": None}
        with prog_lock:
            prog["folded"] += 1
            _p(f"predicting structures {prog['folded']}")
        return DesignResult(design_id=did, sequence=design.sequence, backbone_clashes=bb_clash,
                            model_pdb=fold.model_pdb, aom_clashes=aom_est, aom_s_p1_free=aom_raw,
                            round=cand.round, job_type=cand.job_type, parent_id=cand.parent_id,
                            partial_t=cand.partial_t, ca=ca, **m)

    def _fold_score(cand: Candidate, gpu=None) -> DesignResult:
        return _score_one(cand, _fold_one(cand, gpu))

    workers = max(1, cfg.predictor.fold_workers)
    slurm_mode = cfg.execution.mode == "slurm"
    child_jobs: list[str] = []          # child job ids submitted this run (for scancel on failure)

    def _run_generation(argv, label):
        """Run one rfd4-generate wave. In-process: subprocess (today). Slurm: submit a gpu:1 child job
        and block until it completes (the controller holds no GPU itself)."""
        if slurm_mode:
            jid = slurm.submit_generation(argv, str(out), cfg.execution, name=f"episcaf-gen-{out.name}")
            child_jobs.append(jid)
            if slurm.wait_one(jid, cfg.execution.poll_seconds) != "done":
                raise RuntimeError(f"generation child job {jid} did not complete ({label})")
        else:
            subprocess.run(argv, check=True)

    def _fold_all_slurm(selected, round_idx):
        """Fold `selected` as a gpu:1 SLURM array — one task per chunk of designs, backfilling across the
        cluster — then score on the controller (CPU). Tolerates missing folds: a failed task just drops
        those designs (the gather re-reads whatever landed on disk)."""
        ex = cfg.execution
        n = len(selected)
        chunk_dir = out / "fold_chunks" / f"round_{round_idx}"
        chunk_dir.mkdir(parents=True, exist_ok=True)
        chunks = [selected[i:i + ex.fold_chunk_size] for i in range(0, n, ex.fold_chunk_size)]
        for i, chunk in enumerate(chunks):
            (chunk_dir / f"chunk_{i}.json").write_text(json.dumps(
                [{"design_id": c.design_id, "sequence": c.design.sequence} for c in chunk]))
        af2_dir = out / "af2"
        af2_dir.mkdir(parents=True, exist_ok=True)
        _p(f"predicting structures 0/{n}")
        jid = slurm.submit_fold_array(str(chunk_dir), str(af2_dir), len(chunks), ex, str(out),
                                      name=f"episcaf-fold-{out.name}-r{round_idx}")
        child_jobs.append(jid)
        slurm.wait_array(jid, ex.poll_seconds,
                         progress=lambda d: _p(f"predicting structures {min(d * ex.fold_chunk_size, n)}/{n}"))
        results = []
        for c in selected:                                  # gather: ingest + score each landed fold
            od = af2_dir / f"{c.design_id}_af2"
            try:
                foldres = fold.ingest_af2(str(od), c.design_id)
            except Exception:
                continue                                    # missing/failed fold -> drop (tolerated)
            detail = (timing.parse_colabfold_log(od / "log.txt")
                      if (od / "log.txt").exists() else {"log_found": False})
            rec.record("structure_prediction", float(detail.get("model_seconds") or 0.0),
                       c.design_id, **detail)
            results.append(_score_one(c, foldres))
        return results

    def _fold_all(selected, round_idx=0):
        if not selected:
            return []
        if slurm_mode:
            return _fold_all_slurm(selected, round_idx)
        return fold_selected(selected, _fold_score, workers, timing.visible_gpus())

    all_results: list[DesignResult] = []
    round_rows: list[dict] = []

    rng_seed_base = gen.random_seed_base
    # ---- round 1: de-novo waves (§2.2) ----
    _p("generating scaffolds")
    pool: list[Candidate] = []
    wave = 0
    r1_job_size = (gen.round1_designs_per_job if max_tries >= gen.round1_designs_per_job
                   else gen.designs_per_job)
    if gen.round1_first_wave is not None:
        first_wave = min(gen.round1_first_wave, max_tries)
    elif use_aom:
        first_wave = min(max(3 * target_n, gen.designs_per_job), max_tries)
    else:
        first_wave = min(target_n, max_tries)
    while True:
        if wave == 0:
            batch = first_wave
        else:
            n_passed = sum(1 for c in pool if c.passes)
            batch = wave_size(target_n, n_passed, counter["n"], r1_job_size, max_tries)
        if batch <= 0:
            break
        wave_out = gen_out / f"round_1_wave_{wave}"
        argv = list(rfd4_cmd) + generate.generate_argv(str(spec_path), str(wave_out), batch)[1:]
        with rec.stage("generation", wave=wave, n_requested=batch):
            _run_generation(argv, f"round 1 wave {wave}")
        pool += _ingest(sorted(wave_out.glob("inference_samples/*/*_generated.cif")), 1, "denovo")
        if use_aom:
            scores = [c.backbone_aom for c in pool]
            for c, ok in zip(pool, clash.mark_aom_rank_pool(scores, target_n, cfg.clash.aom_clash_filter_pool)):
                c.passes = ok
            if sum(1 for c in pool if c.passes) >= target_n or counter["n"] >= max_tries:
                break
        wave += 1

    r1_rng = random.Random(rng_seed_base + 1)
    reservoir: list[Candidate] = []
    if gen.use_reservoir:
        selected, reservoir = select_random_survivors(pool, target_n, r1_rng)
    else:
        selected = select_scaffolds(pool, target_n)
    _write_selection(out, 1, selected)
    r1 = _fold_all(selected, 1)
    all_results += r1
    round_rows.append(_round_summary_row(1, "denovo", pool, r1, cfg))

    # ---- seeded partial-diffusion rounds (§2.3): children + fresh de-novo + reservoir fill ----
    round_idx = 1
    while not rounds.should_stop([r.composite for r in all_results], round_idx, cfg):
        seeds = rounds.select_seeds(all_results, cfg)       # best, diverse, pooled over all rounds (§1.3)
        if not seeds:
            break                                           # nothing worth re-noising -> stop early
        round_idx += 1
        _p(f"round {round_idx}: generating children")
        child_pairs = rounds.plan_children(seeds, cfg)
        children: list[Candidate] = []
        for j, (seed, noise) in enumerate(child_pairs):    # (seed, noise) spread, capped
            child_out = gen_out / f"round_{round_idx}_child_{j}"
            child_out.mkdir(parents=True, exist_ok=True)
            child_spec = child_out / "refine.yaml"          # re-noise the seed in place (§1.2)
            generate.write_partial_diffusion_spec(cif_of[seed.design_id], child_spec)
            argv = list(rfd4_cmd) + generate.partial_diffusion_argv(
                str(child_spec), str(child_out), gen.designs_per_job, noise)[1:]
            with rec.stage("generation", wave=f"r{round_idx}c{j}", n_requested=gen.designs_per_job):
                _run_generation(argv, f"round {round_idx} child {j}")
            cifs = sorted(child_out.glob("inference_samples/*/*_generated.cif"))
            children += _ingest(cifs, round_idx, "partial",
                                parents=[seed.design_id] * len(cifs), noise=[noise] * len(cifs))

        fresh_denovo: list[Candidate] = []
        n_denovo_jobs = max(0, gen.seeded_total_jobs - len(child_pairs)) if gen.seeded_total_jobs > 0 else 0
        if n_denovo_jobs > 0:
            denovo_n = n_denovo_jobs * gen.designs_per_job
            denovo_out = gen_out / f"round_{round_idx}_denovo"
            argv = list(rfd4_cmd) + generate.generate_argv(str(spec_path), str(denovo_out), denovo_n)[1:]
            with rec.stage("generation", wave=f"r{round_idx}_denovo", n_requested=denovo_n):
                _run_generation(argv, f"round {round_idx} denovo")
            fresh_denovo = _ingest(
                sorted(denovo_out.glob("inference_samples/*/*_generated.cif")),
                round_idx, "denovo",
            )

        if use_aom:
            c_scores = [c.backbone_aom for c in children]
            for c, ok in zip(children, clash.mark_aom_rank_pool(
                c_scores, gen.af2_children_max_per_round, cfg.clash.aom_clash_filter_pool
            )):
                c.passes = ok
            d_scores = [c.backbone_aom for c in fresh_denovo]
            for c, ok in zip(fresh_denovo, clash.mark_aom_rank_pool(
                d_scores, gen.af2_denovo_max_per_round, cfg.clash.aom_clash_filter_pool
            )):
                c.passes = ok

        # dedupe passing children against every design kept so far, then diversity-pick (§2.3)
        kept = [r for r in all_results if r.ca is not None]
        passing_children = [c for c in children if c.passes and c.ca is not None]
        unique = rounds.dedupe_children(passing_children, kept, cfg)
        child_cap = min(gen.af2_children_max_per_round, gen.af2_cap_per_round)
        sel_children = rounds.farthest_point_select(unique, child_cap)

        # fresh de-novo slots + reservoir fill up to af2_cap_per_round (§1.3 / §2.3)
        rk_rng = random.Random(rng_seed_base + round_idx)
        rem_slots = max(0, gen.af2_cap_per_round - len(sel_children))
        denovo_cap = min(gen.af2_denovo_max_per_round, rem_slots)
        sel_denovo, leftover_denovo = select_random_survivors(fresh_denovo, denovo_cap, rk_rng)

        fill_slots = max(0, gen.af2_cap_per_round - len(sel_children) - len(sel_denovo))
        sel_fill: list[Candidate] = []
        if fill_slots > 0 and (leftover_denovo or (gen.use_reservoir and reservoir)):
            fill_pool = list(leftover_denovo) + (list(reservoir) if gen.use_reservoir else [])
            for c in fill_pool:
                c.passes = True
            sel_fill, new_reservoir = select_random_survivors(fill_pool, fill_slots, rk_rng)
            if gen.use_reservoir:
                reservoir = new_reservoir
        elif gen.use_reservoir:
            reservoir.extend(leftover_denovo)

        selected = sel_children + sel_denovo + sel_fill
        _write_selection(out, round_idx, selected)
        rk = _fold_all(selected, round_idx)
        all_results += rk
        round_rows.append(_round_summary_row(round_idx, "partial", unique + fresh_denovo, rk, cfg))

    # ---- write-out: ranked results + per-round + per-campaign summary (Appendix A) ----
    n_pass = sum(1 for r in all_results
                 if r.composite is not None and r.composite >= cfg.composite.success_composite)
    rec.note(target_scaffolds=target_n, n_generated=counter["n"], rounds=round_idx,
             n_scored=len(all_results), n_passed=n_pass, fold_workers=workers)
    _write_round_summary(out, round_rows)
    summary = _final_summary(epitope, antibody_chains, round_idx, all_results, counter["n"], cfg)
    _write_final_summary(out, summary)
    (out / "campaign.json").write_text(json.dumps(
        {"antigen": antigen_path, "epitope": epitope, "target_scaffolds": target_n,
         "antibody_chains": list(antibody_chains), "rounds": round_idx,
         "n_generated": counter["n"], "n_scored": len(all_results), "summary": summary}, indent=2))
    rec.write(out / "timings.json")                        # before write_results so it lands in the zip
    write_results(out, all_results)
    return all_results


def main():
    import argparse
    from episcaf_service.rfd4 import fold
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--antigen", required=True, help="antigen structure fed to RFD4 (epitope chain)")
    p.add_argument("--epitope", required=True, help="islands, e.g. 'A:205-216;A:278-292'")
    p.add_argument("--native", help="full native complex for clash/RMSD (default: --antigen)")
    p.add_argument("--antibody-chains", default="", help="comma-separated antibody chain ids")
    p.add_argument("--out", required=True)
    p.add_argument("--num-replicates", "--num-scaffolds", dest="num_replicates", type=int,
                   help="N scaffolds to fold (default 32, UI cap 128); RFD4 over-generates to find N "
                        "clash-free backbones, so this is not the number of RFD4 designs made")
    p.add_argument("--rfd4-cmd", default="rfd4-generate", help="generator command (shlex-split)")
    p.add_argument("--colabfold", default="colabfold_batch")
    p.add_argument("--af2-data", required=True, help="ColabFold params dir (--data)")
    p.add_argument("--scale", default="pilot", choices=["pilot", "v7", "v7aom"],
                   help="Engine preset: pilot (small default), v7 (V7.RA), or v7aom (V7.AOM)")
    args = p.parse_args()

    import shlex
    cfg = get_preset(args.scale)
    predictor = fold.ColabFoldAF2(data_dir=args.af2_data, colabfold_bin=args.colabfold, cfg=cfg.predictor)
    ab = tuple(c for c in args.antibody_chains.split(",") if c)
    results = run_campaign(args.antigen, args.epitope, args.out, predictor=predictor, native_path=args.native,
                           antibody_chains=ab, rfd4_cmd=tuple(shlex.split(args.rfd4_cmd)),
                           num_replicates=args.num_replicates, cfg=cfg)
    ranked = sorted((r for r in results if r.composite is not None), key=lambda r: -r.composite)
    print(f"{len(results)} designs scored; top composite "
          f"{ranked[0].composite:.3f} ({ranked[0].design_id})" if ranked else "no designs scored")


if __name__ == "__main__":
    main()
