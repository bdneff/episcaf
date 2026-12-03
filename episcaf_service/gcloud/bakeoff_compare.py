#!/usr/bin/env python3
"""Compare the A100 vs V100 no-MSA fold bake-off.

Reports, per GPU: wall time + GPU-hours (from sacct, if job ids given), fold count, and the
colabfold confidence stats (pLDDT / pTM / mean-PAE). Then a parity check -- the two sides folded
the SAME sequences, so their scores should agree within CUDA numeric noise; a large gap would
mean a hardware/numerics problem, not an expected result.

Usage (on the login node, after both jobs finish):
    python episcaf_service/gcloud/bakeoff_compare.py \
        --bake /tgen_labs/.../pilot/rfd4/_bakeoff_8udz_nomsa \
        --a100-job <JID> --v100-job <JID>

Pure stdlib. Job ids are optional -- without them you still get the fold-level stats.
"""
import argparse
import json
import statistics as st
import subprocess
from pathlib import Path


def scores_for(out_dir: Path):
    rows = {}
    # rglob so we match whether the scores land in <did>_af2/ or flat; derive the id from the
    # filename (colabfold prefixes every output with the query name) rather than the parent dir.
    for sj in sorted(out_dir.rglob("*scores_rank_001*.json")):
        did = sj.name.split("_scores_rank_001")[0]
        s = json.loads(sj.read_text())
        pl = s.get("plddt")
        plddt = st.fmean(pl) if isinstance(pl, list) else float(pl if pl is not None else "nan")
        pae = s.get("pae") or s.get("predicted_aligned_error")
        if isinstance(pae, list):
            flat = [x for row in pae for x in (row if isinstance(row, list) else [row])]
            mpae = st.fmean(flat) if flat else float(s.get("max_pae", "nan"))
        else:
            mpae = float(s.get("max_pae", "nan"))
        rows[did] = {"plddt": plddt, "ptm": float(s.get("ptm", "nan")), "mean_pae": mpae}
    return rows


def sacct(jid):
    if not jid:
        return None
    try:
        out = subprocess.run(
            ["sacct", "-j", str(jid), "-n", "-X", "-P",
             "--format=Elapsed,ElapsedRaw,State,MaxRSS,AllocTRES"],
            capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return None
    if not out:
        return None
    f = out.splitlines()[0].split("|")
    return {"elapsed": f[0], "elapsed_s": int(f[1]) if len(f) > 1 and f[1].isdigit() else None,
            "state": f[2] if len(f) > 2 else "?", "maxrss": f[3] if len(f) > 3 else "",
            "tres": f[4] if len(f) > 4 else ""}


def summarize(name, rows, job):
    print(f"\n=== {name} ===")
    if job:
        line = f"  wall {job['elapsed']}   state {job['state']}"
        if job.get("elapsed_s") is not None:
            line += f"   GPU-hours {job['elapsed_s'] / 3600:.2f}"
            if rows:
                line += f"   per-fold ~{job['elapsed_s'] / len(rows):.0f}s"
        print(line)
        if job.get("maxrss"):
            print(f"  maxRSS {job['maxrss']}   {job['tres']}")
    if rows:
        pl = [r["plddt"] for r in rows.values()]
        pt = [r["ptm"] for r in rows.values()]
        pa = [r["mean_pae"] for r in rows.values()]
        print(f"  folds {len(rows)}   pLDDT {st.fmean(pl):.1f} (min {min(pl):.1f})"
              f"   pTM {st.fmean(pt):.3f}   mean-PAE {st.fmean(pa):.2f}")
    else:
        print("  (no folded scores found yet)")


def main():
    ap = argparse.ArgumentParser(description="Compare the A100/V100 fold bake-off.")
    ap.add_argument("--bake", required=True)
    ap.add_argument("--a100-job")
    ap.add_argument("--v100-job")
    a = ap.parse_args()
    bake = Path(a.bake)

    A = scores_for(bake / "a100_out")
    V = scores_for(bake / "v100_out")
    summarize("A100  (gpu-a100 / axshort)", A, sacct(a.a100_job))
    summarize("V100  (gpu-v100 / vshort)", V, sacct(a.v100_job))

    common = set(A) & set(V)
    if common:
        dpl = [abs(A[d]["plddt"] - V[d]["plddt"]) for d in common]
        print(f"\n=== parity (same {len(common)} sequences) ===")
        print(f"  |dpLDDT| mean {st.fmean(dpl):.2f}  max {max(dpl):.2f}   "
              f"(near-zero expected; a large gap => hardware/numerics issue)")
    if a.a100_job and a.v100_job and A and V:
        print("\n  -> headline: compare the two GPU-hours / per-fold numbers above; the stats "
              "block should match. If V100 wall is only modestly higher and its queue was shorter, "
              "V100 is the better production target.")


if __name__ == "__main__":
    main()
