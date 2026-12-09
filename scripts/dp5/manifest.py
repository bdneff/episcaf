#!/usr/bin/env python3
"""Build, deduplicate, prioritize, and inspect the DP5 Round-1 task manifest.

Reads a `DP5_epiScafTasks.csv` file (`category,PDB,epitope,clashFilterToUse,source,designsToInclude`),
deduplicates identical `(PDB, epitope, clashFilterToUse)` targets under deterministic content-keyed
directory names, orders tasks breadth-first with `polyclonal_responses` first (the 280 rows guaranteed
unchanged in John Altin's trimmed 102-mAb plan), and emits an immutable batch manifest of pending
tasks whose `_DONE.json` receipt has not yet reached `--target-survivors` or `--max-generated`.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import sys
import time
from collections import Counter
from dataclasses import asdict, dataclass, field
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from configs.paths import DP5_RFD4_DIR  # noqa: E402
from scripts.dp5.structure_io import parse_dp5_epitope  # noqa: E402

REQUIRED_COLUMNS = ("category", "PDB", "epitope", "clashFilterToUse", "source", "designsToInclude")
VALID_CLASH_FILTERS = {"AF", "AOM"}

CATEGORY_PRIORITY = {
    "polyclonal_responses": 0,
    "mAb_scaffolding": 1,
    "mAb_epitope_mapping": 2,
    "mAb_scaffolding_dropIslands": 3,
}


def canonicalize_epitope(epitope: str) -> str:
    tokens = [tok.strip() for tok in epitope.split(";") if tok.strip()]
    if not tokens:
        raise ValueError("empty epitope string")
    return ";".join(tokens)


def make_task_key(pdb_id: str, epitope: str, clash_filter: str) -> str:
    """Deterministic, filesystem-safe, case-collision-proof directory key for one target."""
    pdb = pdb_id.strip().lower()
    if not re.fullmatch(r"[a-z0-9]{4}", pdb):
        raise ValueError(f"expected 4-character RCSB PDB ID, got {pdb_id!r}")
    clash = clash_filter.strip().upper()
    if clash not in VALID_CLASH_FILTERS:
        raise ValueError(f"clashFilterToUse must be in {sorted(VALID_CLASH_FILTERS)}, got {clash_filter!r}")
    epi = canonicalize_epitope(epitope)
    digest = hashlib.sha1(f"{pdb}|{epi}|{clash}".encode("utf-8")).hexdigest()[:10]
    slug = re.sub(r"[^A-Za-z0-9_-]+", "_", epi)[:48].strip("_")
    return f"{pdb}__{clash}__{slug}__{digest}"


@dataclass
class TaskRecord:
    task_key: str
    pdb_id: str
    epitope: str
    clash_filter: str
    primary_category: str
    priority: int
    first_csv_row: int
    n_islands: int
    nominal_epitope_length: int
    categories: list[str] = field(default_factory=list)
    sources: list[str] = field(default_factory=list)
    designs_to_include: list[str] = field(default_factory=list)
    csv_rows: list[int] = field(default_factory=list)


def load_and_deduplicate_csv(
    csv_path: str | Path,
    categories_filter: set[str] | None = None,
) -> list[TaskRecord]:
    """Parse `DP5_epiScafTasks.csv`, validate all epitopes, deduplicate, and priority-sort."""
    path = Path(csv_path)
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or any(c not in reader.fieldnames for c in REQUIRED_COLUMNS):
            raise ValueError(
                f"{path} missing required columns {REQUIRED_COLUMNS}; found {reader.fieldnames}"
            )
        by_key: dict[str, TaskRecord] = {}
        for line_idx, row in enumerate(reader, start=2):
            cat = row["category"].strip()
            if categories_filter and cat not in categories_filter:
                continue
            pdb = row["PDB"].strip().lower()
            epi = canonicalize_epitope(row["epitope"])
            clash = row["clashFilterToUse"].strip().upper()
            src = row["source"].strip()
            dti = row["designsToInclude"].strip()

            islands = parse_dp5_epitope(epi)
            nom_len = sum(i.nominal_length for i in islands)
            if nom_len + len(islands) + 1 > 103:
                raise ValueError(
                    f"row {line_idx} ({pdb} {epi}): epitope length {nom_len} across "
                    f"{len(islands)} islands exceeds 103-mer scaffold budget"
                )
            tkey = make_task_key(pdb, epi, clash)
            prio = CATEGORY_PRIORITY.get(cat, 99)

            if tkey not in by_key:
                by_key[tkey] = TaskRecord(
                    task_key=tkey,
                    pdb_id=pdb,
                    epitope=epi,
                    clash_filter=clash,
                    primary_category=cat,
                    priority=prio,
                    first_csv_row=line_idx,
                    n_islands=len(islands),
                    nominal_epitope_length=nom_len,
                    categories=[cat],
                    sources=[src],
                    designs_to_include=[dti],
                    csv_rows=[line_idx],
                )
            else:
                rec = by_key[tkey]
                if cat not in rec.categories:
                    rec.categories.append(cat)
                if src not in rec.sources:
                    rec.sources.append(src)
                if dti not in rec.designs_to_include:
                    rec.designs_to_include.append(dti)
                rec.csv_rows.append(line_idx)
                if prio < rec.priority:
                    rec.priority = prio
                    rec.primary_category = cat

    tasks = sorted(by_key.values(), key=lambda r: (r.priority, r.first_csv_row))
    return tasks


def select_smoke_tasks(tasks: list[TaskRecord]) -> list[TaskRecord]:
    """Pick up to 2 canary tasks covering both clash gates (1 `AOM` polyclonal + 1 `AF` mAb)."""
    out: list[TaskRecord] = []
    first_aom = next((t for t in tasks if t.clash_filter == "AOM"), None)
    first_af = next((t for t in tasks if t.clash_filter == "AF"), None)
    if first_aom is not None:
        out.append(first_aom)
    if first_af is not None and first_af not in out:
        out.append(first_af)
    return out


def is_task_complete(
    run_dir: Path,
    target_survivors: int,
    max_generated: int,
) -> tuple[bool, dict | None]:
    """Check whether `<run_dir>/_DONE.json` satisfies `(target_survivors, max_generated)`."""
    done_path = run_dir / "_DONE.json"
    if not done_path.is_file():
        return False, None
    try:
        receipt = json.loads(done_path.read_text(encoding="utf-8"))
    except Exception:
        return False, None
    n_passed = int(receipt.get("n_passed_prefilter", 0))
    n_gen = int(receipt.get("n_generated_valid", receipt.get("n_generated", 0)))
    satisfied = (n_passed >= target_survivors) or (n_gen >= max_generated)
    return satisfied, receipt


def build_manifests(
    csv_path: str | Path,
    ws_dir: str | Path,
    *,
    target_survivors: int = 200,
    max_generated: int = 1000,
    categories_filter: set[str] | None = None,
    smoke: bool = False,
    batch_tag: str | None = None,
) -> dict:
    """Write `manifest.json`, `manifest.csv`, and an immutable batch file of pending tasks."""
    ws = Path(ws_dir)
    runs_dir = ws / "runs"
    batches_dir = ws / "batches"
    ws.mkdir(parents=True, exist_ok=True)
    runs_dir.mkdir(parents=True, exist_ok=True)
    batches_dir.mkdir(parents=True, exist_ok=True)

    tasks = load_and_deduplicate_csv(csv_path, categories_filter=categories_filter)
    if smoke:
        tasks = select_smoke_tasks(tasks)

    pending: list[dict] = []
    completed: list[dict] = []
    manifest_rows: list[dict] = []

    for rank_idx, t in enumerate(tasks):
        rdir = runs_dir / t.task_key
        done, receipt = is_task_complete(rdir, target_survivors, max_generated)
        t_dict = asdict(t)
        t_dict["priority_rank"] = rank_idx
        t_dict["status"] = "done" if done else "pending"
        t_dict["n_generated"] = int(receipt.get("n_generated", 0)) if receipt else 0
        t_dict["n_passed_prefilter"] = int(receipt.get("n_passed_prefilter", 0)) if receipt else 0
        if done:
            completed.append(t_dict)
        else:
            pending.append(t_dict)
        manifest_rows.append(t_dict)

    # Atomic write of full manifest.json and manifest.csv
    full_payload = {
        "source_csv": str(Path(csv_path).resolve()),
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "target_survivors": target_survivors,
        "max_generated": max_generated,
        "smoke": smoke,
        "n_tasks_total": len(tasks),
        "n_completed": len(completed),
        "n_pending": len(pending),
        "unique_pdbs": sorted({t.pdb_id for t in tasks}),
        "tasks": manifest_rows,
    }
    _atomic_json(ws / "manifest.json", full_payload)

    csv_cols = [
        "priority_rank", "status", "task_key", "primary_category", "pdb_id",
        "epitope", "clash_filter", "n_islands", "nominal_epitope_length",
        "n_generated", "n_passed_prefilter", "categories", "sources",
        "designs_to_include", "csv_rows",
    ]
    tmp_csv = ws / "manifest.csv.tmp"
    with tmp_csv.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=csv_cols)
        w.writeheader()
        for r in manifest_rows:
            w.writerow({
                k: ("|".join(map(str, r[k])) if isinstance(r[k], list) else r[k])
                for k in csv_cols
            })
    os.replace(tmp_csv, ws / "manifest.csv")

    tag = batch_tag or time.strftime("%Y%m%d_%H%M%S", time.gmtime())
    batch_path = batches_dir / f"batch_{tag}.json"
    batch_payload = {
        "batch_tag": tag,
        "source_csv": str(Path(csv_path).resolve()),
        "created_at": full_payload["generated_at"],
        "target_survivors": target_survivors,
        "max_generated": max_generated,
        "smoke": smoke,
        "n_pending": len(pending),
        "tasks": pending,
    }
    _atomic_json(batch_path, batch_payload)
    _atomic_json(ws / "pending_tasks.json", batch_payload)

    return {
        "ws_dir": str(ws),
        "manifest_json": str(ws / "manifest.json"),
        "batch_json": str(batch_path),
        "n_tasks_total": len(tasks),
        "n_completed": len(completed),
        "n_pending": len(pending),
        "unique_pdbs": full_payload["unique_pdbs"],
        "by_category_total": dict(Counter(t.primary_category for t in tasks)),
        "by_category_pending": dict(Counter(t["primary_category"] for t in pending)),
    }


def _atomic_json(path: Path, payload: dict) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", required=True, help="Path to DP5_epiScafTasks.csv")
    ap.add_argument("--ws-dir", default=str(DP5_RFD4_DIR), help="DP5 workspace directory on $WS")
    ap.add_argument("--target-survivors", type=int, default=200,
                    help="Clash-passing backbones to bank per task before stopping waves (default: 200)")
    ap.add_argument("--max-generated", type=int, default=1000,
                    help="Hard cap on RFD4 designs generated per task (default: 1000)")
    ap.add_argument("--categories", default="",
                    help="Optional comma-separated category filter (e.g. polyclonal_responses)")
    ap.add_argument("--smoke", action="store_true",
                    help="Stage only 2 canary tasks (1 AOM polyclonal + 1 AF mAb)")
    ap.add_argument("--batch-tag", default="", help="Optional batch identifier for batch_<tag>.json")
    ap.add_argument("--print-batch-path", action="store_true",
                    help="Print ONLY the batch JSON path to stdout (for sbatch scripting)")
    args = ap.parse_args(argv)

    cats = {c.strip() for c in args.categories.split(",") if c.strip()} or None
    summary = build_manifests(
        args.csv,
        args.ws_dir,
        target_survivors=args.target_survivors,
        max_generated=args.max_generated,
        categories_filter=cats,
        smoke=args.smoke,
        batch_tag=(args.batch_tag or None),
    )
    if args.print_batch_path:
        print(summary["batch_json"])
    else:
        print(
            f"[dp5-manifest] total={summary['n_tasks_total']} unique tasks "
            f"({len(summary['unique_pdbs'])} PDBs) | "
            f"completed={summary['n_completed']} | pending={summary['n_pending']}"
        )
        print(f"[dp5-manifest] pending by category: {summary['by_category_pending']}")
        print(f"[dp5-manifest] batch manifest: {summary['batch_json']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
