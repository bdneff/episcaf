#!/usr/bin/env python3
"""Export completed DP5 Round-1 summaries, sequences, clash scores, and optional selected PDBs.

Uses Python 3 standard library only so it runs directly in base Python on `gemini-data1`.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import os
import sys
import tarfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from configs.paths import DP5_RFD4_DIR  # noqa: E402

SUMMARY_COLUMNS = [
    "task_key",
    "pdb_id",
    "epitope",
    "primary_category",
    "categories",
    "clash_filter",
    "waves_completed",
    "n_generated",
    "n_generated_valid",
    "n_dropped_invalid",
    "n_passed_prefilter",
    "n_selected_for_af2",
    "survival_rate",
    "af_cutoff",
    "aom_cutoff",
    "elapsed_seconds",
    "completed_at",
]

DESIGN_COLUMNS = [
    "task_key",
    "pdb_id",
    "epitope",
    "primary_category",
    "k",
    "design_id",
    "wave",
    "sequence",
    "motif_residue_map",
    "epitope_positions",
    "clash_method",
    "clash_score",
    "af_clashes_shadow",
    "af_clashes_strict",
    "aom_s_p1_free",
    "aom_r_sum_free",
    "passes_prefilter",
    "selected_for_af2",
    "run_pdb_relpath",
    "run_cif_relpath",
]


def _write_csv_atomic(path: Path, fieldnames: list[str], rows: list[dict], *, gzipped: bool = False) -> None:
    tmp = path.with_name(path.name + ".tmp")
    if gzipped:
        with gzip.open(tmp, "wt", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(rows)
    else:
        with tmp.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames)
            w.writeheader()
            w.writerows(rows)
    os.replace(tmp, path)


def export_round1(
    ws_dir: str | Path,
    *,
    categories: set[str] | None = None,
    out_dir: str | Path | None = None,
    tag: str | None = None,
    include_all_designs: bool = True,
    bundle_selected_pdbs: bool = False,
) -> dict:
    """Aggregate completed DP5 Round-1 runs into portable CSV.gz exports and an optional PDB archive."""
    ws = Path(ws_dir)
    manifest_path = ws / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"no manifest.json found in {ws}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    resolved_tag = (tag or "").strip() or ("_".join(sorted(categories)) if categories else "all")
    export_dir = Path(out_dir) if out_dir else (ws / "exports" / resolved_tag)
    export_dir.mkdir(parents=True, exist_ok=True)

    summary_rows: list[dict] = []
    selected_rows: list[dict] = []
    all_rows: list[dict] = []
    exported_tasks: list[tuple[str, Path, list[str]]] = []
    skipped_incomplete = 0

    for t in manifest.get("tasks", []):
        task_cats = {t.get("primary_category", "")} | set(t.get("categories") or [])
        task_cats.discard("")
        if categories and not (task_cats & categories):
            continue

        task_key = t["task_key"]
        run_dir = ws / "runs" / task_key
        done_path = run_dir / "_DONE.json"
        if not done_path.is_file():
            skipped_incomplete += 1
            continue

        rec = json.loads(done_path.read_text(encoding="utf-8"))
        pdb_id = rec.get("pdb_id", t.get("pdb_id", ""))
        epitope = rec.get("epitope", t.get("epitope", ""))
        primary_cat = rec.get("primary_category", t.get("primary_category", ""))
        cats_list = rec.get("categories") or t.get("categories") or []

        summary_rows.append({
            "task_key": task_key,
            "pdb_id": pdb_id,
            "epitope": epitope,
            "primary_category": primary_cat,
            "categories": ";".join(cats_list),
            "clash_filter": rec.get("clash_filter", t.get("clash_filter", "")),
            "waves_completed": rec.get("waves_completed", ""),
            "n_generated": rec.get("n_generated", ""),
            "n_generated_valid": rec.get("n_generated_valid", ""),
            "n_dropped_invalid": rec.get("n_dropped_invalid", ""),
            "n_passed_prefilter": rec.get("n_passed_prefilter", ""),
            "n_selected_for_af2": rec.get("n_selected_for_af2", ""),
            "survival_rate": rec.get("survival_rate", ""),
            "af_cutoff": rec.get("af_cutoff", ""),
            "aom_cutoff": rec.get("aom_cutoff", ""),
            "elapsed_seconds": rec.get("elapsed_seconds", ""),
            "completed_at": rec.get("completed_at", ""),
        })

        filter_csv = run_dir / "tamarind_round1" / "backbone_clash_filter.csv"
        task_selected_pdbs: list[str] = []
        if filter_csv.is_file():
            with filter_csv.open("r", encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh):
                    is_sel = str(row.get("selected_for_af2", "")).strip().lower() == "true"
                    pdb_rel = row.get("pdb_relpath", "")
                    cif_rel = row.get("cif_relpath", "")
                    out_row = {
                        "task_key": task_key,
                        "pdb_id": pdb_id,
                        "epitope": epitope,
                        "primary_category": primary_cat,
                        "k": row.get("k", ""),
                        "design_id": row.get("design_id", ""),
                        "wave": row.get("wave", ""),
                        "sequence": row.get("sequence", ""),
                        "motif_residue_map": row.get("motif_residue_map", ""),
                        "epitope_positions": row.get("epitope_positions", ""),
                        "clash_method": row.get("clash_method", ""),
                        "clash_score": row.get("clash_score", ""),
                        "af_clashes_shadow": row.get("af_clashes_shadow", ""),
                        "af_clashes_strict": row.get("af_clashes_strict", ""),
                        "aom_s_p1_free": row.get("aom_s_p1_free", ""),
                        "aom_r_sum_free": row.get("aom_r_sum_free", ""),
                        "passes_prefilter": row.get("passes_prefilter", ""),
                        "selected_for_af2": row.get("selected_for_af2", ""),
                        "run_pdb_relpath": f"runs/{task_key}/{pdb_rel}" if pdb_rel else "",
                        "run_cif_relpath": f"runs/{task_key}/{cif_rel}" if cif_rel else "",
                    }
                    if include_all_designs:
                        all_rows.append(out_row)
                    if is_sel:
                        selected_rows.append(out_row)
                        if pdb_rel:
                            task_selected_pdbs.append(pdb_rel)

        exported_tasks.append((task_key, run_dir, task_selected_pdbs))

    summary_path = export_dir / f"{resolved_tag}_task_summary.csv"
    selected_path = export_dir / f"{resolved_tag}_selected.csv.gz"
    _write_csv_atomic(summary_path, SUMMARY_COLUMNS, summary_rows, gzipped=False)
    _write_csv_atomic(selected_path, DESIGN_COLUMNS, selected_rows, gzipped=True)
    outputs = [summary_path, selected_path]

    all_path: Path | None = None
    if include_all_designs:
        all_path = export_dir / f"{resolved_tag}_all_designs.csv.gz"
        _write_csv_atomic(all_path, DESIGN_COLUMNS, all_rows, gzipped=True)
        outputs.append(all_path)

    tar_path: Path | None = None
    if bundle_selected_pdbs:
        tar_path = export_dir / f"{resolved_tag}_selected_pdbs.tar.gz"
        tmp_tar = tar_path.with_name(tar_path.name + ".tmp")
        with tarfile.open(tmp_tar, "w:gz", compresslevel=6) as tf:
            tf.add(summary_path, arcname=summary_path.name)
            tf.add(selected_path, arcname=selected_path.name)
            for task_key, run_dir, task_selected_pdbs in exported_tasks:
                for rel_meta in (
                    "tamarind_round1/rfd4_designs.csv",
                    "tamarind_round1/backbone_clash_filter.csv",
                    "af2_selection_R1.csv",
                    "af2_round1_candidates.fasta",
                ):
                    meta_path = run_dir / rel_meta
                    if meta_path.is_file():
                        tf.add(meta_path, arcname=f"{task_key}/{rel_meta}")
                for pdb_rel in task_selected_pdbs:
                    pdb_file = run_dir / pdb_rel
                    if not pdb_file.is_file():
                        raise FileNotFoundError(
                            f"missing selected_for_af2 PDB {pdb_file} for task {task_key}"
                        )
                    tf.add(pdb_file, arcname=f"{task_key}/{pdb_rel}")
        os.replace(tmp_tar, tar_path)
        outputs.append(tar_path)

    return {
        "ws_dir": str(ws),
        "out_dir": str(export_dir),
        "tag": resolved_tag,
        "tasks_exported": len(exported_tasks),
        "skipped_incomplete": skipped_incomplete,
        "selected_rows": len(selected_rows),
        "all_design_rows": len(all_rows),
        "summary_csv": str(summary_path),
        "selected_csv_gz": str(selected_path),
        "all_designs_csv_gz": (str(all_path) if all_path else None),
        "selected_pdbs_tar_gz": (str(tar_path) if tar_path else None),
        "output_files": [str(p) for p in outputs],
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ws-dir", default=str(DP5_RFD4_DIR))
    ap.add_argument(
        "--categories",
        default="",
        help="Optional comma-separated category filter (e.g. polyclonal_responses)",
    )
    ap.add_argument("--out-dir", default="", help="Output directory (defaults to <ws_dir>/exports/<tag>)")
    ap.add_argument("--tag", default="", help="Filename prefix tag (defaults to sorted categories or 'all')")
    ap.add_argument("--selected-only", action="store_true", help="Skip writing <tag>_all_designs.csv.gz")
    ap.add_argument(
        "--bundle-selected-pdbs",
        action="store_true",
        help="Also archive selected Appendix-A .pdb files + per-task CSVs into <tag>_selected_pdbs.tar.gz",
    )
    args = ap.parse_args(argv)

    cats = {c.strip() for c in args.categories.split(",") if c.strip()} or None
    rep = export_round1(
        args.ws_dir,
        categories=cats,
        out_dir=(args.out_dir or None),
        tag=(args.tag or None),
        include_all_designs=not args.selected_only,
        bundle_selected_pdbs=args.bundle_selected_pdbs,
    )
    print(
        f"[dp5-export] tag={rep['tag']} | tasks_exported={rep['tasks_exported']} "
        f"(skipped_incomplete={rep['skipped_incomplete']}) | "
        f"selected_rows={rep['selected_rows']} | all_design_rows={rep['all_design_rows']}"
    )
    for fpath in rep["output_files"]:
        size_mb = Path(fpath).stat().st_size / (1024.0 * 1024.0)
        print(f"  {fpath} ({size_mb:.2f} MB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
