#!/usr/bin/env python3
"""Reproduce John's §6 24-epitope evaluation panel (RFD4_pipeline_description Figure 1) from our
platform's completed runs, and emit a Table-6.1-shaped comparison.

Each completed run writes `final_summary.csv` (one per-epitope row) and `final_results.csv` (one row
per scored design) — shipped in designs.zip and kept at `$WS/pilot/rfd4/<rid>/`. Point `--runs-dir` at
a tree holding the 24 runs (any directory layout: we glob for `final_summary.csv` and read the sibling
`final_results.csv`). The epitope label comes from the summary's `epitope` column, so run-dir names
don't matter.

Renders a 4-panel figure, x-axis = epitopes ordered by best composite (John's Figure 1 layout):
  A  epitope-RMSD of the top-10 designs .......... box per epitope
  B  composite of the top-10 designs ............. box per epitope, with the success = 1.8 line
  C  distinct progenitors in the top 10 .......... bar per epitope
  D  weighted Tamarind-hours (John §2.4 unit) ..... bar per epitope
and writes our per-epitope table (Table 6.1 shape) to `<out>/our_table_6_1.csv`.

If `--john <csv>` is given (John's Table 6.1 transcribed from the PDF; columns at least `epitope` +
any of `best_composite,designs_pass,median_epitope_rmsd_top10,distinct_progenitors_top10,weighted_hours`),
also writes `<out>/comparison.csv` (ours vs his, joined on epitope) and a best-composite scatter with a
y=x line. The honest comparison is WHICH epitopes pass + the ranking, not absolute pass-counts (scale
and MSA source differ from Tamarind) — the script computes the rank correlation + pass-set overlap and
never fabricates John's numbers.

Provenance: record the exact command in manuscript/figures/FIGURES.md. Example:
  python scripts/reproduce_rfd4_benchmark.py --runs-dir ~/Downloads/episcaf_benchmark \
      --out results/rfd4_benchmark --john results/john_table_6_1.csv
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

SUCCESS_COMPOSITE = 1.8   # John §1.3 pass bar (mirrors config.CompositeConfig.success_composite)
TOP_N = 10                # the "top 10" the §6.2 panel summarizes


def _num(x):
    try:
        v = float(x)
        return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def _read_rows(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def load_runs(runs_dir: Path) -> list[dict]:
    """One record per epitope: its summary row + the top-10 design lists from final_results.csv."""
    runs = []
    for summ_path in sorted(runs_dir.rglob("final_summary.csv")):
        rows = _read_rows(summ_path)
        if not rows:
            continue
        s = rows[0]                                        # final_summary.csv is a single row
        epitope = s.get("epitope") or summ_path.parent.name
        rec = {
            "epitope": epitope,
            "run_dir": str(summ_path.parent),
            "best_composite": _num(s.get("best_composite")),
            "designs_pass": _num(s.get("designs_pass")),
            "designs_scored": _num(s.get("designs_scored")),
            "median_epitope_rmsd_top10": _num(s.get("median_epitope_rmsd_top10")),
            "distinct_progenitors_top10": _num(s.get("distinct_progenitors_top10")),
            "weighted_hours": _num(s.get("weighted_hours")),
            "rounds": _num(s.get("rounds")),
            "top10_composite": [],
            "top10_epitope_rmsd": [],
        }
        fr = summ_path.parent / "final_results.csv"
        if fr.is_file():
            designs = _read_rows(fr)
            scored = [(d, _num(d.get("composite"))) for d in designs]
            scored = [(d, c) for d, c in scored if c is not None]
            scored.sort(key=lambda dc: -dc[1])
            top = scored[:TOP_N]
            rec["top10_composite"] = [c for _, c in top]
            rec["top10_epitope_rmsd"] = [e for e in (_num(d.get("epitope_rmsd")) for d, _ in top)
                                         if e is not None]
            # recompute summary fields from the per-design data when the summary omitted them
            if rec["best_composite"] is None and top:
                rec["best_composite"] = top[0][1]
            if rec["designs_pass"] is None:
                rec["designs_pass"] = sum(1 for _, c in scored if c >= SUCCESS_COMPOSITE)
        runs.append(rec)
    return runs


def write_our_table(runs: list[dict], out: Path) -> Path:
    cols = ["epitope", "best_composite", "designs_pass", "designs_scored",
            "median_epitope_rmsd_top10", "distinct_progenitors_top10", "weighted_hours", "rounds",
            "run_dir"]
    path = out / "our_table_6_1.csv"
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in runs:
            w.writerow({c: ("" if r.get(c) is None else r.get(c)) for c in cols})
    return path


def make_figure(runs: list[dict], out: Path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception as e:  # noqa: BLE001
        print(f"[harness] matplotlib unavailable ({e}); wrote CSVs only, skipping the figure.")
        return None
    order = sorted(runs, key=lambda r: (r["best_composite"] is None, -(r["best_composite"] or 0)))
    labels = [r["epitope"] for r in order]
    x = range(len(order))
    ACCENT, NEUTRAL, BAD = "#2b6cb0", "#9aa7b8", "#c0392b"

    fig, (axA, axB, axC, axD) = plt.subplots(4, 1, figsize=(max(8, len(order) * 0.5), 11), sharex=True)

    def _box(ax, key, title, ylabel, hline=None):
        data = [r[key] if r[key] else [float("nan")] for r in order]
        bp = ax.boxplot(data, positions=list(x), widths=0.6, patch_artist=True, showfliers=False)
        for patch in bp["boxes"]:
            patch.set_facecolor(NEUTRAL)
            patch.set_alpha(0.65)
        for med in bp["medians"]:
            med.set_color("#1a1a1a")
        if hline is not None:
            ax.axhline(hline, ls="--", lw=1.2, color=BAD, label=f"success = {hline}")
            ax.legend(loc="upper right", fontsize=8, frameon=False)
        ax.set_title(title, loc="left", fontsize=11)
        ax.set_ylabel(ylabel, fontsize=9)
        ax.grid(axis="y", lw=0.4, alpha=0.4)

    def _bar(ax, key, title, ylabel):
        vals = [r[key] or 0 for r in order]
        ax.bar(list(x), vals, width=0.7, color=ACCENT, alpha=0.85)
        ax.set_title(title, loc="left", fontsize=11)
        ax.set_ylabel(ylabel, fontsize=9)
        ax.grid(axis="y", lw=0.4, alpha=0.4)

    _box(axA, "top10_epitope_rmsd", "A · epitope RMSD of top-10 designs", "epitope RMSD (Å)")
    _box(axB, "top10_composite", "B · composite of top-10 designs", "composite", hline=SUCCESS_COMPOSITE)
    _bar(axC, "distinct_progenitors_top10", "C · distinct progenitors in top 10", "count")
    _bar(axD, "weighted_hours", "D · weighted Tamarind-hours (§2.4 unit)", "WH")

    axD.set_xticks(list(x))
    axD.set_xticklabels(labels, rotation=90, fontsize=8)
    axD.set_xlabel("epitope (ordered by best composite)", fontsize=9)
    fig.suptitle("RFD4 24-epitope evaluation panel (our platform) — cf. John §6 Figure 1", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.98))
    path = out / "figure1_panel.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def compare_john(runs: list[dict], john_csv: Path, out: Path):
    john = {r.get("epitope"): r for r in _read_rows(john_csv)}
    ours = {r["epitope"]: r for r in runs}
    shared = [e for e in ours if e in john]
    fields = ["best_composite", "designs_pass", "median_epitope_rmsd_top10",
              "distinct_progenitors_top10", "weighted_hours"]
    rows = []
    for e in sorted(ours, key=lambda e: -(ours[e]["best_composite"] or 0)):
        row = {"epitope": e, "in_john": e in john}
        for f in fields:
            row[f"ours_{f}"] = ours[e].get(f)
            row[f"john_{f}"] = _num(john[e].get(f)) if e in john else None
        rows.append(row)
    comp = out / "comparison.csv"
    with comp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # honest comparison: pass-set overlap + best-composite rank correlation on the shared epitopes
    def passes(d):
        dp = _num(d.get("designs_pass"))
        return dp is not None and dp > 0
    ours_pass = {e for e in shared if passes(ours[e])}
    john_pass = {e for e in shared if passes(john[e])}
    overlap = ours_pass & john_pass
    print(f"[harness] shared epitopes: {len(shared)}/{len(ours)}")
    print(f"[harness] pass-set — ours {len(ours_pass)}, John {len(john_pass)}, overlap {len(overlap)}")
    if ours_pass ^ john_pass:
        print(f"[harness] disagreements: only-ours={sorted(ours_pass - john_pass)} "
              f"only-John={sorted(john_pass - ours_pass)}")
    rho = _spearman([ours[e]["best_composite"] for e in shared],
                    [_num(john[e].get("best_composite")) for e in shared])
    if rho is not None:
        print(f"[harness] best-composite Spearman rank correlation (ours vs John): {rho:.3f}")

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        xs = [_num(john[e].get("best_composite")) for e in shared]
        ys = [ours[e]["best_composite"] for e in shared]
        pts = [(a, b, e) for a, b, e in zip(xs, ys, shared) if a is not None and b is not None]
        if pts:
            fig, ax = plt.subplots(figsize=(5.5, 5.5))
            ax.scatter([p[0] for p in pts], [p[1] for p in pts], color="#2b6cb0", alpha=0.8)
            lo = min(min(p[0] for p in pts), min(p[1] for p in pts), 0)
            hi = max(max(p[0] for p in pts), max(p[1] for p in pts))
            ax.plot([lo, hi], [lo, hi], ls="--", lw=1, color="#9aa7b8")
            for a, b, e in pts:
                ax.annotate(e, (a, b), fontsize=7, alpha=0.7)
            ax.set_xlabel("John best composite (Table 6.1)")
            ax.set_ylabel("our best composite")
            ax.set_title("Best composite: ours vs John (y=x = parity)")
            ax.grid(lw=0.4, alpha=0.4)
            fig.tight_layout()
            fig.savefig(out / "best_composite_scatter.png", dpi=150)
            plt.close(fig)
    except Exception as e:  # noqa: BLE001
        print(f"[harness] scatter skipped ({e})")
    return comp


def _spearman(a, b):
    pairs = [(x, y) for x, y in zip(a, b) if x is not None and y is not None]
    if len(pairs) < 3:
        return None

    def ranks(vals):
        order = sorted(range(len(vals)), key=lambda i: vals[i])
        r = [0.0] * len(vals)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and vals[order[j + 1]] == vals[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    ra, rb = ranks([p[0] for p in pairs]), ranks([p[1] for p in pairs])
    n = len(pairs)
    mean_a, mean_b = sum(ra) / n, sum(rb) / n
    cov = sum((ra[i] - mean_a) * (rb[i] - mean_b) for i in range(n))
    va = math.sqrt(sum((x - mean_a) ** 2 for x in ra))
    vb = math.sqrt(sum((x - mean_b) ** 2 for x in rb))
    return cov / (va * vb) if va and vb else None


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs-dir", required=True, type=Path, help="tree holding the completed runs")
    ap.add_argument("--out", required=True, type=Path, help="output dir for the figure + tables")
    ap.add_argument("--john", type=Path, default=None, help="John's Table 6.1 as CSV (optional)")
    a = ap.parse_args(argv)
    a.out.mkdir(parents=True, exist_ok=True)

    runs = load_runs(a.runs_dir)
    if not runs:
        raise SystemExit(f"no final_summary.csv found under {a.runs_dir}")
    print(f"[harness] loaded {len(runs)} epitope run(s) from {a.runs_dir}")
    tbl = write_our_table(runs, a.out)
    print(f"[harness] wrote {tbl}")
    fig = make_figure(runs, a.out)
    if fig:
        print(f"[harness] wrote {fig}")
    if a.john:
        if not a.john.is_file():
            print(f"[harness] --john {a.john} not found; skipping the John comparison.")
        else:
            comp = compare_john(runs, a.john, a.out)
            print(f"[harness] wrote {comp}")


if __name__ == "__main__":
    main()
