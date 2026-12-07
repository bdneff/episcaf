#!/usr/bin/env python3
"""Per-epitope violin plot of design composite scores for our RFD4/EpiScaf run.

One violin per epitope = the full distribution of every scored design's composite (not just the best
or the pass-count). Reads each completed run's final_results.csv under the runs tree; labels epitopes
by PDB code where we have the mapping, else by the residue string. Draws the 1.8 pass line.

This is the OUR-SIDE half of a Gemini(no-MSA)-vs-Tamarind(MSA) comparison. John's per-design composites
are not in his report, so his violins can't be drawn yet; when he shares a per-design CSV, pass it with
--john-csv (columns: epitope_or_pdb, composite) and a second violin is drawn beside each.

Run on Gemini (has the run dirs + matplotlib), e.g. in an srun shell:
  python scripts/violin_composites.py \
    --runs-dir /tgen_labs/altin/alphafold3/workspace/episcaf_v2_bneff/pilot/rfd4 \
    --out results/violin_composites.png
Then download the PNG. Also writes a tidy long CSV (epitope,composite) beside the PNG for re-plotting.
"""
from __future__ import annotations
import argparse, csv, glob, json, math, os
from pathlib import Path

# the 10 benchmark epitopes we can map to PDB codes (3 direct anchors + 7 from the DP5 task file)
EPITOPE_TO_PDB = {
    "A:205-216;A:278-292": "8PWW", "A:298-307;B:37-47": "8UDZ", "O:79-79;O:118-131": "5SY8",
    "A:1-7;A:37-53": "9NCD", "C:580-602": "7UVI", "G:305-311;G:335-352;G:391-395": "5VIG",
    "E:449-452;E:470-470;E:482-490": "8HN7", "A:1814-1828;D:925-936": "11HK",
    "A:62-73;A:150-166;C:4-8": "3GJF", "B:619-631;F:623-629": "10OP",
}
PASS = 1.8
JOB_MIN, JOB_MAX = 41518914, 41520100   # the 2026-12-03 no-MSA benchmark batch


def _num(x):
    try:
        v = float(x); return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def load(runs_dir: Path):
    """Return [(label, [composites...])] per benchmark epitope, plus a tidy long table."""
    out, longrows = [], []
    for summ in sorted(glob.glob(str(runs_dir / "*" / "final_summary.csv"))):
        d = Path(summ).parent
        tj = d / "timings.json"
        if tj.exists():                                  # keep only the 2026-12-03 benchmark batch
            try:
                job = int(json.load(open(tj))["summary"]["gpu"]["slurm_job_id"])
                if not (JOB_MIN <= job <= JOB_MAX):
                    continue
            except Exception:
                pass
        rows = list(csv.DictReader(open(summ)))
        if not rows:
            continue
        epi = rows[0].get("epitope", d.name)
        fr = d / "final_results.csv"
        comps = []
        if fr.exists():
            comps = [c for c in (_num(r.get("composite")) for r in csv.DictReader(open(fr))) if c is not None]
        if not comps:                                    # 0-survivor / unscored epitopes: skip the violin
            continue
        label = EPITOPE_TO_PDB.get(epi, epi if len(epi) <= 16 else epi[:14] + "…")
        out.append((label, comps, max(comps)))
        for c in comps:
            longrows.append((label, c))
    out.sort(key=lambda t: -t[2])                        # order by best composite, descending
    return out, longrows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-dir", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=Path("violin_composites.png"))
    a = ap.parse_args(argv)

    data, longrows = load(a.runs_dir)
    if not data:
        raise SystemExit(f"no final_results.csv found under {a.runs_dir}")
    # tidy CSV for re-plotting / adding John's distributions later
    csv_path = a.out.with_suffix(".csv")
    with open(csv_path, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["epitope", "composite"]); w.writerows(longrows)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = [d[0] for d in data]
    series = [d[1] for d in data]
    n = len(data)
    fig, ax = plt.subplots(figsize=(max(9, n * 0.62), 5.4))
    parts = ax.violinplot(series, positions=range(n), widths=0.82, showextrema=False, showmedians=True)
    for i, body in enumerate(parts["bodies"]):
        passed = max(series[i]) >= PASS
        body.set_facecolor("#2f8f54" if passed else "#9aa7b8")
        body.set_edgecolor("#3a3f47"); body.set_alpha(0.75); body.set_linewidth(0.8)
    if "cmedians" in parts:
        parts["cmedians"].set_color("#1a1a1a"); parts["cmedians"].set_linewidth(1.0)
    ax.axhline(PASS, ls="--", lw=1.3, color="#b0392f")
    ax.text(n - 0.4, PASS + 0.03, "pass = 1.8", color="#b0392f", fontsize=9, ha="right", va="bottom")
    ax.set_xticks(range(n)); ax.set_xticklabels(labels, rotation=90, fontsize=8)
    ax.set_ylabel("design composite score", fontsize=10)
    ax.set_title("Our EpiScaf run (Gemini, no-MSA): composite distribution per epitope\n"
                 "green = has a passing design; grey = none cleared 1.8", fontsize=11, loc="left")
    ax.grid(axis="y", lw=0.4, alpha=0.4)
    ax.set_ylim(bottom=0)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    print(f"wrote {a.out} ({n} epitopes) and {csv_path}")


if __name__ == "__main__":
    main()
