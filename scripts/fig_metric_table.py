#!/usr/bin/env python3
"""Render the DP4 scoring-metric universe (the 15-feature modeling set) as a 16:9 slide table.

Feature list + blocks from results/dp4_ml/dp4_ml_findings.tex (Table tab:features); composite
weights pulled live from episcaf_analysis.presets so the "in composite" column matches the code.
Short descriptions are presentation summaries. Matches the palette/header of fig_composite_sigmoids.

Run (from repo root):
    /usr/bin/python3 scripts/fig_metric_table.py --out results/metric_table_slide.png
"""
import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from episcaf_analysis.presets import ANTIBODY_SOFTGATE as SG, TWELVEMER as TM

INK, SUB, ACCENT, MID, GRID, PANEL = "#1a2026", "#5c6670", "#2f6fd6", "#c2740a", "#dfe4ea", "#f6f8fa"
SGW = SG["metrics"]   # softgate weights
TMW = TM["metrics"]   # no-antibody (cylinder) weight

# rows: (metric, short description, composite-mark, direction)
DESIGN = [
    ("af3_n_clash_res",      "antibody clash — accessibility",        f"✓ {SGW['af3_n_clash_res']['weight']:.2f}", "low"),
    ("cylinder_native_aware","accessibility surrogate (no Ab)",             f"✓ {TMW['cylinder_native_aware']['weight']:.2f}", "low"),
    ("epitope_chunk_rmsd",   "epitope fidelity (RMSD to native)",           f"✓ {SGW['epitope_chunk_rmsd']['weight']:.2f}", "low"),
    ("overall_rmsd",         "global fold accuracy (RMSD)",                 f"✓ {SGW['overall_rmsd']['weight']:.2f}", "low"),
    ("epitope_pae",          "intra-epitope PAE",                           f"✓ {SGW['epitope_pae']['weight']:.2f}", "low"),
    ("mean_pae",             "whole-complex PAE",                           "gate", "low"),
    ("scaffold_pae",         "intra-scaffold PAE",                          "", "low"),
    ("ptm",                  "AF3 predicted TM-score",                      "", "high"),
    ("island_index",         "epitope-island descriptor",                  "", None),
]
SECONDARY = [
    ("helix",     "epitope helix content",        "", "learned"),
    ("strand",    "epitope strand content",       "", "learned"),
    ("n_islands", "number of contiguous islands", "", "fewer"),
]
DYNAMICS = [
    ("epi_bfac_z",   "bound-state rigidity, B-factor z  ★", "", "low"),
    ("epi_gnm_dfit", "Δ network flexibility on binding",     "", "low"),
    ("epi_dsasa",    "surface buried on binding",                "", "more"),
]
DIRG = {"low": "↓", "high": "↑", "more": "↑", "fewer": "↓", "learned": "~", None: ""}


def draw_rows(fig, rows, x_metric, x_desc, x_markR, x_dirR, y0, dy):
    for i, (metric, desc, mark, direction) in enumerate(rows):
        y = y0 - i * dy
        if i % 2 == 1:
            fig.add_artist(Rectangle((x_metric - 0.012, y - dy * 0.46), (x_dirR - x_metric) + 0.03,
                                     dy * 0.92, facecolor=PANEL, edgecolor="none", transform=fig.transFigure))
        fig.text(x_metric, y, metric, fontsize=10.5, color=INK, va="center", family="DejaVu Sans Mono")
        fig.text(x_desc, y, desc, fontsize=11, color=SUB, va="center")
        if mark:
            col = ACCENT if mark.startswith("✓") else MID
            fig.text(x_markR, y, mark, fontsize=11.5, color=col, va="center", ha="right",
                     fontweight="bold" if mark.startswith("✓") else "normal")
        fig.text(x_dirR, y, DIRG[direction], fontsize=13, color=SUB, va="center", ha="right")


def subhead(fig, x, y, text):
    fig.text(x, y, text, fontsize=13.5, color=ACCENT, fontweight="bold", va="center")
    fig.add_artist(Rectangle((x, y - 0.028), 0.40, 0.0022, facecolor=GRID, transform=fig.transFigure))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/metric_table_slide.png")
    args = ap.parse_args()

    fig = plt.figure(figsize=(13.33, 7.5), dpi=200)
    fig.patch.set_facecolor("white")

    # header band
    fig.add_artist(Rectangle((0, 0.885), 1.0, 0.115, facecolor=ACCENT, transform=fig.transFigure))
    fig.text(0.035, 0.945, "Scoring metrics", fontsize=27, fontweight="bold", color="white", va="center")
    fig.text(0.035, 0.907, "the DP4 feature set — everything we fit on (15 features, three blocks)",
             fontsize=13.5, color="#e8f0fd", va="center")
    fig.text(0.965, 0.927, "composite scorer uses 4–5 of these", fontsize=13, color="white",
             va="center", ha="right", style="italic")

    # LEFT panel: design metrics
    subhead(fig, 0.035, 0.80, "Design metrics (9)  ·  per design, AF3 + geometry")
    draw_rows(fig, DESIGN, x_metric=0.035, x_desc=0.225, x_markR=0.475, x_dirR=0.508, y0=0.745, dy=0.0625)

    # RIGHT panel: secondary structure + dynamics
    subhead(fig, 0.545, 0.80, "Epitope secondary structure (3)  ·  per-epitope counts")
    draw_rows(fig, SECONDARY, x_metric=0.550, x_desc=0.695, x_markR=0.930, x_dirR=0.965, y0=0.745, dy=0.0625)
    subhead(fig, 0.545, 0.545, "Native context & dynamics (3)  ·  native complex")
    draw_rows(fig, DYNAMICS, x_metric=0.550, x_desc=0.695, x_markR=0.930, x_dirR=0.965, y0=0.490, dy=0.0625)
    fig.text(0.550, 0.300,
             "★ strongest new feature.  Also computed: epi_gnm_apo / epi_gnm_holo —",
             fontsize=10.5, color=SUB, va="center")
    fig.text(0.550, 0.268, "apo flexibility alone does not separate binders (p = 0.76).",
             fontsize=10.5, color=SUB, va="center")

    # footer band: legend + Shapley
    fig.add_artist(FancyBboxPatch((0.035, 0.035), 0.93, 0.135,
                                  boxstyle="round,pad=0.004,rounding_size=0.012",
                                  facecolor=PANEL, edgecolor=GRID, lw=1.2, transform=fig.transFigure))
    fig.text(0.055, 0.128,
             "$\\checkmark$ w = in composite (weight)     gate = Lawson four-filter     "
             "$\\downarrow$ lower is better     $\\uparrow$ higher is better     ~ learned nonlinear shape",
             fontsize=11.5, color=INK, va="center")
    fig.text(0.055, 0.067,
             "Block-Shapley ROC-AUC gain:   secondary structure +0.128   >   design metrics +0.109   "
             ">   dynamics +0.059     (label: is_pass / assay binding)",
             fontsize=11.5, color=SUB, va="center")

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    fig.savefig(args.out, facecolor="white")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
