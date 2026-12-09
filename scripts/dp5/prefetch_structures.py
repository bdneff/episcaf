#!/usr/bin/env python3
"""Prefetch and verify RCSB mmCIF (`.cif.gz`) structures for DP5 Round-1 tasks.

Downloads `https://files.rcsb.org/download/<PDB>.cif.gz` into `<ws_dir>/structures/<pdb>.cif.gz`
with polite concurrency, retries, and atomic `.part` -> `.cif.gz` renames, then optionally verifies
that every pending task's epitope residues and N/CA/C/O backbone atoms resolve cleanly before any
GPU array job is submitted.
"""
from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import json
import os
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from configs.paths import DP5_RFD4_DIR  # noqa: E402
from episcaf_analysis.aomclash import score as aom_score  # noqa: E402
from scripts.dp5.manifest import load_and_deduplicate_csv  # noqa: E402
from scripts.dp5.structure_io import (  # noqa: E402
    build_aom_target,
    detect_focal_antibody_chains,
    parse_dp5_epitope,
    read_native_structure,
    resolve_epitope_residues,
)

RCSB_URL_TEMPLATE = "https://files.rcsb.org/download/{pdb_upper}.cif.gz"


def find_cached_structure(structures_dir: Path, pdb_id: str) -> Path | None:
    """Locate an already-cached `.cif.gz`, `.cif`, `.pdb.gz`, or `.pdb` for `pdb_id`."""
    low = pdb_id.lower()
    up = pdb_id.upper()
    for candidate in (
        f"{low}.cif.gz", f"{up}.cif.gz",
        f"{low}.cif", f"{up}.cif",
        f"{low}.pdb.gz", f"{up}.pdb.gz",
        f"{low}.pdb", f"{up}.pdb",
    ):
        p = structures_dir / candidate
        if p.is_file() and p.stat().st_size > 64:
            return p
    return None


def _valid_cif_gz(path: Path) -> bool:
    if not path.is_file() or path.stat().st_size < 128:
        return False
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if "_atom_site." in line:
                    return True
    except Exception:
        return False
    return False


def download_one_mmcif(
    pdb_id: str,
    structures_dir: Path,
    *,
    retries: int = 4,
    timeout: float = 45.0,
    url_template: str = RCSB_URL_TEMPLATE,
) -> tuple[str, str, Path | None]:
    """Ensure `<pdb>.cif.gz` exists in `structures_dir`. Returns `(pdb_id, status, path)`."""
    low = pdb_id.lower()
    existing = find_cached_structure(structures_dir, low)
    if existing is not None:
        if existing.name.endswith(".cif.gz") and not _valid_cif_gz(existing):
            existing.unlink(missing_ok=True)
        else:
            return low, "cached", existing

    dest = structures_dir / f"{low}.cif.gz"
    part = structures_dir / f".{low}.cif.gz.part.{os.getpid()}"
    url = url_template.format(pdb_upper=low.upper(), pdb_lower=low)
    last_err = ""

    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "episcaf-dp5-prefetch/1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
            part.write_bytes(data)
            if not _valid_cif_gz(part):
                part.unlink(missing_ok=True)
                raise ValueError(f"downloaded file for {low} lacked _atom_site loop")
            os.replace(part, dest)
            return low, "downloaded", dest
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as exc:
            last_err = str(exc)
            part.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(1.5 * attempt)

    return low, f"failed: {last_err}", None


def prefetch_all(
    pdb_ids: list[str],
    structures_dir: Path,
    *,
    workers: int = 4,
) -> dict[str, str]:
    """Download missing mmCIFs for `pdb_ids` into `structures_dir`."""
    structures_dir.mkdir(parents=True, exist_ok=True)
    unique_pdbs = sorted({p.strip().lower() for p in pdb_ids if p.strip()})
    statuses: dict[str, str] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futs = {pool.submit(download_one_mmcif, p, structures_dir): p for p in unique_pdbs}
        for fut in concurrent.futures.as_completed(futs):
            pdb, status, _ = fut.result()
            statuses[pdb] = status
    return statuses


def verify_tasks_against_structures(
    tasks: list[dict],
    structures_dir: Path,
    aom_map_path: str = aom_score.DEFAULT_MAP,
) -> tuple[list[dict], list[dict]]:
    """Verify every task's PDB file, epitope backbone atoms, and AF/AOM clash context.

    Returns `(valid_tasks, failed_records)` where each failed record has `{task_key, pdb_id, epitope, error}`.
    """
    by_pdb: dict[str, list[dict]] = {}
    for t in tasks:
        by_pdb.setdefault(t["pdb_id"].lower(), []).append(t)

    valid_by_key: dict[str, dict] = {}
    failed: list[dict] = []

    for pdb_id, pdb_tasks in sorted(by_pdb.items()):
        spath = find_cached_structure(structures_dir, pdb_id)
        if spath is None:
            for t in pdb_tasks:
                failed.append({
                    "task_key": t["task_key"], "pdb_id": pdb_id,
                    "epitope": t["epitope"], "error": f"structure file missing in {structures_dir}",
                })
            continue
        try:
            struct = read_native_structure(spath)
        except Exception as exc:
            for t in pdb_tasks:
                failed.append({
                    "task_key": t["task_key"], "pdb_id": pdb_id,
                    "epitope": t["epitope"], "error": f"structure parse failed: {exc}",
                })
            continue
        for t in pdb_tasks:
            try:
                islands = parse_dp5_epitope(t["epitope"])
                epi_res, per_isl = resolve_epitope_residues(struct, islands)
                cf = t.get("clash_filter", "").upper()
                if cf == "AF":
                    ab_ch = detect_focal_antibody_chains(struct, islands, epi_res)
                    if not ab_ch:
                        raise ValueError("no focal antibody chain detected within 4.5 A")
                elif cf == "AOM":
                    tgt = build_aom_target(
                        struct, islands, per_isl, pdb_id=pdb_id, aom_map_path=aom_map_path,
                    )
                    if tgt is None:
                        raise ValueError("AOMclash epitope frame undefined (<20 local CA)")
                valid_by_key[t["task_key"]] = t
            except Exception as exc:
                failed.append({
                    "task_key": t["task_key"], "pdb_id": pdb_id,
                    "epitope": t["epitope"], "error": str(exc),
                })

    # Preserve original priority ordering of valid tasks
    ordered_valid = [t for t in tasks if t["task_key"] in valid_by_key]
    return ordered_valid, failed


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    src_group = ap.add_mutually_exclusive_group(required=True)
    src_group.add_argument("--batch-json", help="Batch/manifest JSON produced by manifest.py")
    src_group.add_argument("--csv", help="DP5_epiScafTasks.csv path")
    ap.add_argument("--ws-dir", default=str(DP5_RFD4_DIR), help="DP5 workspace directory on $WS")
    ap.add_argument("--structures-dir", default="",
                    help="Override structure cache dir (default: <ws-dir>/structures)")
    ap.add_argument("--workers", type=int, default=4, help="Parallel RCSB download threads (default: 4)")
    ap.add_argument("--verify-epitopes", action="store_true",
                    help="Verify every task's epitope residues and AF/AOM clash context")
    ap.add_argument("--quarantine-from-batch", action="store_true",
                    help="If verifying --batch-json, quarantine invalid tasks to quarantined_tasks.json "
                         "and rewrite --batch-json with valid tasks so good tasks still launch")
    args = ap.parse_args(argv)

    ws = Path(args.ws_dir)
    sdir = Path(args.structures_dir) if args.structures_dir else (ws / "structures")
    batch_payload = None
    if args.batch_json:
        batch_payload = json.loads(Path(args.batch_json).read_text(encoding="utf-8"))
        task_dicts = batch_payload.get("tasks", [])
    else:
        recs = load_and_deduplicate_csv(args.csv)
        task_dicts = [
            {
                "task_key": r.task_key,
                "pdb_id": r.pdb_id,
                "epitope": r.epitope,
                "clash_filter": r.clash_filter,
            }
            for r in recs
        ]

    pdb_ids = sorted({t["pdb_id"].lower() for t in task_dicts})
    print(f"[dp5-prefetch] checking {len(pdb_ids)} unique RCSB structures in {sdir} ...")
    statuses = prefetch_all(pdb_ids, sdir, workers=args.workers)
    n_cached = sum(1 for v in statuses.values() if v == "cached")
    n_dl = sum(1 for v in statuses.values() if v == "downloaded")
    failed_dl = {k: v for k, v in statuses.items() if v not in ("cached", "downloaded")}
    print(f"[dp5-prefetch] cached={n_cached}, downloaded={n_dl}, failed={len(failed_dl)}")
    if failed_dl and not args.quarantine_from_batch:
        for pdb, msg in sorted(failed_dl.items())[:20]:
            print(f"  ERROR {pdb}: {msg}", file=sys.stderr)
        return 1

    if args.verify_epitopes and task_dicts:
        print(f"[dp5-prefetch] verifying epitope coordinates & clash contexts across {len(task_dicts)} tasks ...")
        valid_tasks, failed_tasks = verify_tasks_against_structures(task_dicts, sdir)
        if failed_tasks:
            for item in failed_tasks[:30]:
                print(
                    f"  VERIFY WARNING {item['task_key']} ({item['pdb_id']} {item['epitope']}): {item['error']}",
                    file=sys.stderr,
                )
            if args.quarantine_from_batch and args.batch_json and batch_payload is not None:
                ws.mkdir(parents=True, exist_ok=True)
                qpath = ws / "quarantined_tasks.json"
                qtmp = ws / "quarantined_tasks.json.tmp"
                qtmp.write_text(json.dumps(failed_tasks, indent=2) + "\n", encoding="utf-8")
                os.replace(qtmp, qpath)

                batch_payload["tasks"] = valid_tasks
                batch_payload["n_pending"] = len(valid_tasks)
                batch_payload["n_quarantined"] = len(failed_tasks)
                btmp = Path(args.batch_json).with_suffix(".json.tmp")
                btmp.write_text(json.dumps(batch_payload, indent=2) + "\n", encoding="utf-8")
                os.replace(btmp, Path(args.batch_json))
                print(
                    f"[dp5-prefetch] quarantined {len(failed_tasks)} tasks -> {qpath}; "
                    f"{len(valid_tasks)} valid tasks remain in {args.batch_json}",
                    file=sys.stderr,
                )
                if not valid_tasks:
                    return 2
            else:
                print(f"[dp5-prefetch] {len(failed_tasks)} epitope verification errors", file=sys.stderr)
                return 2
        else:
            print(f"[dp5-prefetch] all {len(task_dicts)} tasks verified cleanly.")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
