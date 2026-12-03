#!/usr/bin/env python3
"""Build the fixed sequence set for the A100-vs-V100 no-MSA fold bake-off.

Reads the sequences a completed (MSA-on) run already folded -- it wrote them to
<run>/fold_chunks/round_*/chunk_*.json as [{"design_id","sequence"}, ...] -- de-dupes, takes
the first N by (round, chunk) order, and writes them as ONE chunk (chunk_0.json) so each GPU
folds the identical set in a single gpu:1 task (index 0). Using the SAME sequences both sides
makes it a controlled comparison: only the GPU (and, vs the source run, the MSA toggle) differ.

Idempotent + atomic: if chunk_0.json already holds the right N ids it is left alone, so the
A100 and V100 jobs can both call this harmlessly. Pure stdlib -- runs under the engine venv.
"""
import argparse
import json
import os
import sys
from pathlib import Path


def collect(src_run: Path):
    designs, seen = [], set()
    chunk_files = sorted(
        src_run.glob("fold_chunks/round_*/chunk_*.json"),
        key=lambda p: (p.parent.name, int(p.stem.split("_")[1])),
    )
    for cf in chunk_files:
        for d in json.loads(cf.read_text()):
            did = d["design_id"]
            if did in seen:
                continue
            seen.add(did)
            designs.append({"design_id": did, "sequence": d["sequence"]})
    return designs


def main():
    ap = argparse.ArgumentParser(description="Build chunk_0.json for the fold bake-off.")
    ap.add_argument("--src-run", required=True, help="completed run dir (has fold_chunks/round_*/)")
    ap.add_argument("--n", type=int, default=24, help="designs to fold on each GPU")
    ap.add_argument("--out", required=True, help="chunk dir to write chunk_0.json into")
    a = ap.parse_args()

    src, out = Path(a.src_run), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    target = out / "chunk_0.json"

    pool = collect(src)
    if not pool:
        sys.exit(f"[prep] no fold_chunks under {src}/fold_chunks/round_*/ -- "
                 f"is SRC_RID the right (MSA-on, controller) run?")
    picked = pool[: a.n]

    if target.exists():
        existing = json.loads(target.read_text())
        if [d["design_id"] for d in existing] == [d["design_id"] for d in picked]:
            print(f"[prep] chunk_0.json already holds the right {len(picked)} designs; keeping it.")
            return

    tmp = out / f"chunk_0.json.tmp.{os.getpid()}"
    tmp.write_text(json.dumps(picked))
    os.replace(tmp, target)
    print(f"[prep] wrote {len(picked)} designs (of {len(pool)} available) -> {target}")
    print("[prep] ids: " + ", ".join(d["design_id"] for d in picked))


if __name__ == "__main__":
    main()
