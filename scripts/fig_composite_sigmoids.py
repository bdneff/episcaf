#!/usr/bin/env python3
"""Render the composite scorer's four sigmoid-gated metrics + the Lawson pass-bonus as a PNG.

Reads the adopted known-antibody preset (episcaf_analysis.presets.ANTIBODY_SOFTGATE) directly, so
the figure always matches the code: four metrics, each a saturating sigmoid
    sigma(x) = 1 / (1 + exp(k*(x - midpoint)))        (better="low" -> s=+1, a decreasing gate)
weighted and summed to a base in [0,1], plus a soft-AND pass bonus (gain 2) for designs clearing all
four Lawson filters, so a full passer always outranks a non-passer (max score ~3).

Two layouts:
    --layout rows    tall document panel, one metric per row (default)
    --layout slide   16:9 slide, four metrics across + a formula footer band

Run (from repo root):
    /usr/bin/python3 scripts/fig_composite_sigmoids.py --layout slide --out results/composite_sigmoids_slide.png
"""
import argparse
import os
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from episcaf_analysis.presets import ANTIBODY_SOFTGATE as A

# readable label + a sensible x-range per metric (column name -> (label, xmax, unit))
META = {
    "af3_n_clash_res":    ("Accessibility", 15.0, "clash residues"),
    "epitope_chunk_rmsd": ("Epitope RMSD",  3.0,  "Å"),
    "overall_rmsd":       ("Overall RMSD",  4.0,  "Å"),
    "epitope_pae":        ("Epitope PAE",   6.0,  "Å"),
}
INK, SUB, ACCENT, MID, GRID, PANEL = "#1a2026", "#5c6670", "#2f6fd6", "#c2740a", "#dfe4ea", "#f6f8fa"


def sigmoid(x, m, k):  # better="low" => s=+1 => decreasing gate around midpoint m
    return 1.0 / (1.0 + np.exp(k * (x - m)))


def lawson_str(pb):
    c = pb["criteria"]
    return (f"epitope_chunk_rmsd ≤ {c['epitope_chunk_rmsd']:g}      "
            f"overall_rmsd ≤ {c['overall_rmsd']:g}      "
            f"mean_pae < {c['mean_pae']:g}      af3_n_clash_res = 0")


def render_slide(metrics, order, pb, out):
    fig = plt.figure(figsize=(13.33, 7.5), dpi=200)
    fig.patch.set_facecolor("white")

    # header
    fig.add_artist(Rectangle((0, 0.885), 1.0, 0.115, facecolor=ACCENT, transform=fig.transFigure))
    fig.text(0.035, 0.945, "Composite score", fontsize=27, fontweight="bold", color="white", va="center")
    fig.text(0.035, 0.907,
             "preset ANTIBODY_SOFTGATE  —  four sigmoid-gated metrics, lower is better",
             fontsize=13.5, color="#e8f0fd", va="center")
    fig.text(0.965, 0.927, "$\\sigma(x)=\\dfrac{1}{1+e^{\\,k(x-m)}}$",
             fontsize=18, color="white", va="center", ha="right")

    centers = [0.145, 0.385, 0.625, 0.865]
    cw, ax_w, ax_h, ax_b = 0.205, 0.175, 0.275, 0.47
    wmax = max(metrics[c]["weight"] for c in order)
    for cx, col in zip(centers, order):
        p = metrics[col]; w, m, k = p["weight"], p["midpoint"], p["k"]
        label, xmax, unit = META[col]

        # column header + weight chip + proportional bar
        fig.text(cx, 0.835, label, fontsize=16, fontweight="bold", color=INK, ha="center", va="center")
        fig.text(cx, 0.788, f"weight {w:.2f}", fontsize=12.5, color=ACCENT, fontweight="bold",
                 ha="center", va="center")
        bar_w = cw * 0.74
        fig.add_artist(Rectangle((cx - bar_w / 2, 0.760), bar_w, 0.012,
                                 facecolor=GRID, transform=fig.transFigure))
        fig.add_artist(Rectangle((cx - bar_w / 2, 0.760), bar_w * (w / wmax), 0.012,
                                 facecolor=ACCENT, transform=fig.transFigure))

        # sigmoid curve
        ax = fig.add_axes([cx - ax_w / 2, ax_b, ax_w, ax_h]); ax.set_facecolor(PANEL)
        xs = np.linspace(0, xmax, 400)
        ax.plot(xs, sigmoid(xs, m, k), color=ACCENT, lw=3.0)
        ax.axvline(m, color=MID, ls="--", lw=1.6)
        ax.text(m, 1.08, f"m = {m:g}", color=MID, fontsize=11, fontweight="bold", ha="center", va="bottom")
        ax.set_xlim(0, xmax); ax.set_ylim(-0.04, 1.14)
        ax.set_yticks([0, 1]); ax.set_xticks([0, m, xmax])
        ax.set_xlabel(unit, fontsize=11, color=SUB, labelpad=2)
        ax.tick_params(labelsize=10, colors=SUB, length=3)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color(GRID)
        ax.grid(True, color=GRID, lw=0.7, alpha=0.7)

        # equation
        fig.text(cx, 0.335, f"$\\sigma=\\dfrac{{1}}{{1+e^{{\\,{k:g}(x-{m:g})}}}}$",
                 fontsize=15, color=INK, ha="center", va="center")

    # footer band
    fig.add_artist(FancyBboxPatch((0.035, 0.035), 0.93, 0.235,
                                  boxstyle="round,pad=0.004,rounding_size=0.012",
                                  facecolor=PANEL, edgecolor=GRID, lw=1.2, transform=fig.transFigure))
    fig.text(0.055, 0.225, "$S=\\sum_i w_i\\,\\sigma_i(x_i)\\;+\\;\\mathrm{gain}\\cdot P$",
             fontsize=18, color=INK, va="center")
    fig.text(0.46, 0.225, f"gain = {pb['gain']:g}", fontsize=16, color=ACCENT, fontweight="bold", va="center")
    fig.text(0.60, 0.225, f"→  max score ≈ {1 + pb['gain']:g}   "
             f"(base $\\in[0,1]$ + bonus $\\in[0,{pb['gain']:g}]$)",
             fontsize=13.5, color=INK, va="center")
    fig.text(0.055, 0.145,
             f"pass bonus $P=\\prod_j \\sigma(x_j;m_j,k={pb['k']:g})\\approx 1$ "
             "only when all four Lawson filters pass:",
             fontsize=13, color=INK, va="center")
    fig.text(0.075, 0.075, lawson_str(pb), fontsize=12.5, color=SUB, va="center",
             family="DejaVu Sans Mono")

    fig.savefig(out, facecolor="white")
    return fig


def render_rows(metrics, order, pb, out):
    n = len(order)
    fig = plt.figure(figsize=(9.2, 2.05 * n + 2.0), dpi=200)
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(n + 1, 2, width_ratios=[1.32, 1.0],
                          height_ratios=[1.0] * n + [1.18], hspace=0.55, wspace=0.12,
                          left=0.045, right=0.965, top=0.9, bottom=0.055)
    fig.text(0.045, 0.962, "Composite score — four sigmoid-gated metrics",
             fontsize=16, fontweight="bold", color=INK, ha="left")
    fig.text(0.045, 0.932,
             "preset ANTIBODY_SOFTGATE  ·  each metric $\\sigma(x)=1/(1+e^{\\,k(x-m)})$  "
             "(lower is better)  ·  weights sum to 1 → base in [0,1]",
             fontsize=10.5, color=SUB, ha="left")
    for i, col in enumerate(order):
        p = metrics[col]; w, m, k = p["weight"], p["midpoint"], p["k"]
        label, xmax, unit = META[col]
        axl = fig.add_subplot(gs[i, 0]); axl.axis("off"); axl.set_xlim(0, 1); axl.set_ylim(0, 1)
        axl.plot(0.015, 0.74, marker="o", ms=9, color=ACCENT, clip_on=False)
        axl.text(0.055, 0.74, label, fontsize=13, fontweight="bold", color=INK, va="center")
        axl.text(0.055, 0.44, f"weight {w:.2f}      midpoint m = {m:g}      steepness k = {k:g}",
                 fontsize=10.5, color=SUB, va="center")
        axl.text(0.055, 0.12, f"$\\sigma(x)=\\dfrac{{1}}{{1+e^{{\\,{k:g}\\,(x-{m:g})}}}}$",
                 fontsize=13.5, color=INK, va="center")
        axr = fig.add_subplot(gs[i, 1]); axr.set_facecolor(PANEL)
        xs = np.linspace(0, xmax, 400)
        axr.plot(xs, sigmoid(xs, m, k), color=ACCENT, lw=2.4)
        axr.axvline(m, color=MID, ls="--", lw=1.3)
        axr.text(m, 1.06, f"m={m:g}", color=MID, fontsize=8.5, ha="center", va="bottom")
        axr.set_xlim(0, xmax); axr.set_ylim(-0.04, 1.12)
        axr.set_yticks([0, 1]); axr.set_xticks([0, m, xmax])
        axr.set_xlabel(unit, fontsize=8.5, color=SUB, labelpad=1)
        axr.tick_params(labelsize=8, colors=SUB, length=3)
        for s in ("top", "right"):
            axr.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            axr.spines[s].set_color(GRID)
        axr.grid(True, color=GRID, lw=0.6, alpha=0.7)
    axf = fig.add_subplot(gs[n, :]); axf.axis("off"); axf.set_xlim(0, 1); axf.set_ylim(0, 1)
    axf.add_patch(plt.Rectangle((0, 0), 1, 1, facecolor=PANEL, edgecolor=GRID, lw=1.0))
    axf.text(0.02, 0.80, "$S=\\sum_i w_i\\,\\sigma_i(x_i)\\;+\\;\\mathrm{gain}\\cdot P$"
             f"        gain = {pb['gain']:g}", fontsize=14, color=INK, va="center")
    axf.text(0.02, 0.50, f"pass bonus  $P=\\prod_j \\sigma(x_j;\\,m_j,\\,k={pb['k']:g})\\approx 1$  "
             "iff all four Lawson filters pass:", fontsize=11, color=INK, va="center")
    axf.text(0.035, 0.28, lawson_str(pb), fontsize=10.5, color=SUB, va="center", family="DejaVu Sans Mono")
    axf.text(0.02, 0.08, f"base $\\in[0,1]$   +   bonus $\\in[0,{pb['gain']:g}]$   →   max score ≈ "
             f"{1 + pb['gain']:g}   (gain > 1 so every passer outranks every non-passer)",
             fontsize=10.5, color=INK, va="center")
    fig.savefig(out, facecolor="white", bbox_inches="tight")
    return fig


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--layout", choices=["rows", "slide"], default="rows")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    metrics = A["metrics"]; order = list(metrics); pb = A["pass_bonus"]
    out = args.out or (f"results/composite_sigmoids_{args.layout}.png"
                       if args.layout == "slide" else "results/composite_sigmoids.png")
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    (render_slide if args.layout == "slide" else render_rows)(metrics, order, pb, out)
    print(f"wrote {out}  [{args.layout}]")
    print("weights sum:", round(sum(metrics[c]['weight'] for c in order), 3),
          "| gain:", pb["gain"], "| max score:", 1 + pb["gain"])


if __name__ == "__main__":
    main()
