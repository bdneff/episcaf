#!/usr/bin/env python3
"""Summarize live DP5 Round-1 progress on `$WS` across categories."""
from __future__ import annotations

import argparse
import json
import statistics
import sys
from collections import defaultdict
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from configs.paths import DP5_RFD4_DIR  # noqa: E402


def summarize_ws(ws_dir: str | Path) -> dict:
    ws = Path(ws_dir)
    mpath = ws / "manifest.json"
    if not mpath.is_file():
        raise FileNotFoundError(f"no manifest.json found in {ws}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    runs_dir = ws / "runs"

    by_cat: dict[str, dict[str, int]] = defaultdict(
        lambda: {"total": 0, "done": 0, "in_progress": 0, "pending": 0, "generated": 0, "passed": 0}
    )
    survival_rates: list[float] = []

    for t in manifest.get("tasks", []):
        cat = t.get("primary_category", "unknown")
        bucket = by_cat[cat]
        bucket["total"] += 1
        rdir = runs_dir / t["task_key"]
        done_p = rdir / "_DONE.json"
        prog_p = rdir / "_PROGRESS.json"
        if done_p.is_file():
            rec = json.loads(done_p.read_text(encoding="utf-8"))
            bucket["done"] += 1
            bucket["generated"] += int(rec.get("n_generated_valid", 0))
            bucket["passed"] += int(rec.get("n_passed_prefilter", 0))
            survival_rates.append(float(rec.get("survival_rate", 0.0)))
        elif prog_p.is_file():
            rec = json.loads(prog_p.read_text(encoding="utf-8"))
            bucket["in_progress"] += 1
            bucket["generated"] += int(rec.get("n_generated_valid", 0))
            bucket["passed"] += int(rec.get("n_passed_prefilter", 0))
        else:
            bucket["pending"] += 1

    return {
        "ws_dir": str(ws),
        "n_tasks_total": len(manifest.get("tasks", [])),
        "by_category": dict(by_cat),
        "median_survival_rate": round(statistics.median(survival_rates), 4) if survival_rates else None,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--ws-dir", default=str(DP5_RFD4_DIR))
    args = ap.parse_args(argv)

    rep = summarize_ws(args.ws_dir)
    print(f"DP5 Round-1 Workspace: {rep['ws_dir']} ({rep['n_tasks_total']} unique tasks)")
    print(f"{'Category':30s} {'Done':>6s} {'Active':>7s} {'Pending':>8s} {'Total':>6s} {'Generated':>10s} {'Passed':>9s}")
    print("-" * 82)
    tot_d = tot_a = tot_p = tot_t = tot_g = tot_s = 0
    for cat, b in rep["by_category"].items():
        print(
            f"{cat:30s} {b['done']:6d} {b['in_progress']:7d} {b['pending']:8d} "
            f"{b['total']:6d} {b['generated']:10d} {b['passed']:9d}"
        )
        tot_d += b["done"]
        tot_a += b["in_progress"]
        tot_p += b["pending"]
        tot_t += b["total"]
        tot_g += b["generated"]
        tot_s += b["passed"]
    print("-" * 82)
    print(f"{'TOTAL':30s} {tot_d:6d} {tot_a:7d} {tot_p:8d} {tot_t:6d} {tot_g:10d} {tot_s:9d}")
    if rep["median_survival_rate"] is not None:
        print(f"Median clash-filter survival rate across completed tasks: {rep['median_survival_rate']:.1%}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
