"""One fold-array task (config.ExecutionConfig.mode == "slurm"): fold a CHUNK of designs on one GPU.

Invoked by the controller's fold array as
    python -m episcaf_service.rfd4.fold_task --chunk-dir <dir> --af2-dir <dir> --index $SLURM_ARRAY_TASK_ID
Reads `<chunk-dir>/chunk_<index>.json` (a list of {"design_id","sequence"}) and folds each design with
the same ColabFold backend the in-process path uses, writing the ingest_af2 contract files into
`<af2-dir>/<design_id>_af2/`. The controller then ingests + scores those on the CPU side.

A chunk holds several designs so one task amortizes the colabfold model-weight load. Idempotent: a
design whose rank_001 PDB already exists is skipped, so a resubmitted/failed task is cheap to rerun.

Tool paths come from the inherited env (same as handoff_rfd4_job): EPISCAF_AF2_DATA, EPISCAF_COLABFOLD.
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import os
import sys
from pathlib import Path

from episcaf_service.rfd4 import fold
from episcaf_service.rfd4.config import DEFAULT


def _env_use_msa() -> bool:
    """EPISCAF_USE_MSA=0/false/no/off -> single-sequence folding (no MSA). Default (unset) = MSA on,
    so the benchmark stays one-to-one with John; a no-MSA run just sets the env in the controller."""
    return os.environ.get("EPISCAF_USE_MSA", "1").strip().lower() not in ("0", "false", "no", "off")


def _already_folded(af2_dir: Path, design_id: str) -> bool:
    od = af2_dir / f"{design_id}_af2"
    return bool(list(od.glob(f"{design_id}_unrelaxed_rank_001_*.pdb")))


def run(chunk_path: Path, af2_dir: Path) -> int:
    chunk = json.loads(chunk_path.read_text())
    pcfg = dataclasses.replace(DEFAULT.predictor, use_msa=_env_use_msa())
    predictor = fold.ColabFoldAF2(data_dir=os.environ["EPISCAF_AF2_DATA"],
                                  colabfold_bin=os.environ.get("EPISCAF_COLABFOLD", "colabfold_batch"),
                                  cfg=pcfg)
    af2_dir.mkdir(parents=True, exist_ok=True)
    todo = [(it["design_id"], it["sequence"]) for it in chunk
            if not _already_folded(af2_dir, it["design_id"])]
    skipped = len(chunk) - len(todo)
    if skipped:                                         # idempotent resubmit: keep what already folded
        print(f"[fold_task] {skipped} already folded, skipping", flush=True)
    if not todo:
        return 0
    # Fold the whole chunk in ONE colabfold call: the model weights load and JIT-compile once for the
    # chunk instead of once per design (the dominant cost for small single-sequence folds). If that call
    # crashes, retry per-design so one bad sequence can't sink the rest of the chunk.
    try:
        done = set(predictor.predict_many(todo, str(af2_dir)))
    except Exception as e:  # noqa: BLE001
        print(f"[fold_task] batch fold failed ({e}); retrying per-design", file=sys.stderr, flush=True)
        done = set()
        for did, seq in todo:
            try:
                predictor.predict(seq, did, str(af2_dir))   # writes <af2_dir>/<did>_af2/<did>_*rank_001*
                done.add(did)
            except Exception as e2:  # noqa: BLE001
                print(f"[fold_task] FAILED {did}: {e2}", file=sys.stderr, flush=True)
    failures = 0
    for did, _ in todo:
        if did in done:
            print(f"[fold_task] folded {did}", flush=True)
        else:
            failures += 1
            print(f"[fold_task] MISSING {did}", file=sys.stderr, flush=True)
    return failures


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Fold one chunk of designs (RFD4 controller fold array).")
    ap.add_argument("--chunk-dir", required=True)
    ap.add_argument("--af2-dir", required=True)
    ap.add_argument("--index", type=int, required=True)
    a = ap.parse_args(argv)
    chunk_path = Path(a.chunk_dir) / f"chunk_{a.index}.json"
    if not chunk_path.is_file():
        print(f"[fold_task] no chunk at {chunk_path}", file=sys.stderr)
        return 2
    failures = run(chunk_path, Path(a.af2_dir))
    # Non-zero only if the whole chunk failed — a partial failure still leaves good folds for the
    # gather step, and the array task shouldn't be marked FAILED when most designs succeeded.
    chunk_n = len(json.loads(chunk_path.read_text()))
    return 1 if (chunk_n and failures == chunk_n) else 0


if __name__ == "__main__":
    raise SystemExit(main())
