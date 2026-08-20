#!/usr/bin/env python3
"""
Dimension D -- small-multiples dot / dumbbell figure (EXPLORATORY ALTERNATIVE).

One coherent idiom (dots on shared species rows), four metric panels side by
side, each with its OWN x-scale:

  Panel 1  Genome coverage (%)        higher better  -- DUMBBELL: light
           connector from best single de-novo tool (dark-gray dot = max of
           HiTE/EDTA/RM2) to RLB (red dot); faint gray dots for the other two
           single tools; small gold dot for curated Public; only the RLB value
           is labelled.
  Panel 2  In-library redundancy (%)  lower better   -- Cleveland dot-strip:
           HiTE/EDTA/RM2 as gray dots (best single = min redundancy in dark
           gray), RLB red. NO gold (Public is copy-level, not comparable to
           consensus libraries).
  Panel 3  Unknown (%)                lower better   -- dot-strip, gray single
           tools (best single = min Unknown% in dark gray) + red RLB, faint
           gold dot for Public. RLB is middling (honest).
  Panel 4  Library size (Mb)          cost           -- dot-strip, gray single
           tools (best single = min Total_Mb in dark gray) + red RLB. No Public
           (copy-level). Honest cost panel.

Shared layout: y-axis = the 5 species as rows, ordered TOP->BOTTOM by genome
coverage descending (Z.mays, D.rerio, O.sativa, D.melanogaster, A.thaliana);
species labelled only on the leftmost panel. Per-point value labels are dropped
everywhere except the single RLB value on the coverage panel. One compact
shared legend at the bottom.

Reads, under the 4_evalD directory:
  1_inform/<species>.inform.tsv          (coverage / Unknown / size)
  2_redun/<species>/redun_summary.tsv    (headline redundancy at c=0.80,
                                          coverage_aS_aL=0.80)

NEW output files -- does NOT overwrite Fig_dimD_core_all_species.* or
Fig_dimD_dumbbell_coverage.*.
"""

import argparse
import csv
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42

# -- colours (D's per-tool red for RLB; grays for single tools; goldenrod gold)
RLB_COLOR = "#C44E52"   # RLB (repair_cluster) -- highlighted, red
BEST_GRAY = "#6E6E6E"   # best single de-novo tool (dark gray anchor)
OTHER_GRAY = "#B9B9B9"  # other single de-novo tools (faint)
CONNECT = "#D2D2D2"     # dumbbell connector line
GOLD = "#DAA520"        # curated reference (Public / RepBase-style), goldenrod

SPINE_GRAY = "#BFBFBF"
TXT_GRAY = "#777777"

# species: (display label, directory token), TOP -> BOTTOM by coverage desc.
SPECIES = [
    ("Z. mays",         "Zea_mays"),
    ("D. rerio",        "Danio_rerio"),
    ("O. sativa",       "Oryza_sativa"),
    ("D. melanogaster", "Drosophila_melanogaster"),
    ("A. thaliana",     "Arabidopsis_thaliana"),
]
SINGLE_TOOLS = ["HiTE", "EDTA", "RM2"]
RLB_LIB = "repair_cluster"     # = RLB-full
GOLD_LIB = "Public"            # = curated gold


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_species(evald, sp_dir):
    """Return dict metric -> {library: value} for one species."""
    inform_path = os.path.join(evald, "1_inform", sp_dir + ".inform.tsv")
    redun_path = os.path.join(evald, "2_redun", sp_dir, "redun_summary.tsv")

    inform = {r["Library"]: r for r in read_tsv(inform_path)}
    redun = {}
    if os.path.exists(redun_path):
        for r in read_tsv(redun_path):
            if r["c_identity"] == "0.80" and r["coverage_aS_aL"] == "0.80":
                redun[r["Library"]] = float(r["Redundancy_pct"])

    def inf(lib, col):
        return float(inform[lib][col]) if lib in inform else float("nan")

    out = {"cov": {}, "unknown": {}, "size": {}, "redun": {}}
    for lib in SINGLE_TOOLS + [RLB_LIB, GOLD_LIB]:
        out["cov"][lib] = inf(lib, "Genome_cov_pct")
        out["unknown"][lib] = inf(lib, "Unknown_pct")
        out["size"][lib] = inf(lib, "Total_Mb")
        out["redun"][lib] = redun.get(lib, float("nan"))
    return out


def style_axis(ax, xlim, xticks, title):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(SPINE_GRAY)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.grid(False)
    ax.set_xlim(*xlim)
    ax.set_xticks(xticks)
    ax.tick_params(axis="x", length=3, width=0.8, color=SPINE_GRAY,
                   labelsize=8, labelcolor="#333333")
    ax.tick_params(axis="y", length=0)
    ax.set_title(title, fontsize=9.5, pad=15, color="#222222")


def draw_strip(ax, ys, data, metric, gold=False):
    """Cleveland dot-strip: single tools gray, best single de-novo tool dark
    gray, RLB red, optional gold Public. Every strip metric (redundancy /
    Unknown / size) is lower-better, so the best single de-novo tool is the
    MINIMUM value among HiTE/EDTA/RM2."""
    for i, y in enumerate(ys):
        d = data[i][metric]
        singles = {t: d[t] for t in SINGLE_TOOLS if not math.isnan(d[t])}
        best_t = min(singles, key=singles.get) if singles else None
        for t in SINGLE_TOOLS:
            v = d[t]
            if not math.isnan(v):
                ax.scatter(v, y, s=28,
                           color=BEST_GRAY if t == best_t else OTHER_GRAY,
                           zorder=2, edgecolors="none")
        if gold:
            g = d[GOLD_LIB]
            if not math.isnan(g):
                ax.scatter(g, y, s=30, color=GOLD, zorder=3,
                           edgecolors="white", linewidths=0.4)
        r = d[RLB_LIB]
        if not math.isnan(r):
            ax.scatter(r, y, s=54, color=RLB_COLOR, zorder=4,
                       edgecolors="white", linewidths=0.5)


def draw_dumbbell(ax, ys, data):
    """Coverage panel: best-single -> RLB dumbbell, faint others, gold dot."""
    for i, y in enumerate(ys):
        d = data[i]["cov"]
        singles = {t: d[t] for t in SINGLE_TOOLS if not math.isnan(d[t])}
        best_t = max(singles, key=singles.get)
        best_v = singles[best_t]
        rlb_v = d[RLB_LIB]
        # connector (best single -> RLB)
        ax.plot([best_v, rlb_v], [y, y], color=CONNECT, lw=2.4, zorder=1,
                solid_capstyle="round")
        # other single tools (faint)
        for t, v in singles.items():
            if t == best_t:
                continue
            ax.scatter(v, y, s=22, color=OTHER_GRAY, zorder=2, edgecolors="none")
        # curated gold (Public) -- small solid dot, NOT a big diamond
        g = d[GOLD_LIB]
        if not math.isnan(g):
            ax.scatter(g, y, s=32, color=GOLD, zorder=3, edgecolors="white",
                       linewidths=0.4)
        # best single de-novo tool (dark gray) = dumbbell anchor
        ax.scatter(best_v, y, s=46, color=BEST_GRAY, zorder=4,
                   edgecolors="white", linewidths=0.5)
        # RLB (red) -- highlighted end of the dumbbell
        ax.scatter(rlb_v, y, s=58, color=RLB_COLOR, zorder=5,
                   edgecolors="white", linewidths=0.5)
        # only-labelled value: RLB coverage, small, to the right
        ax.annotate(f"{rlb_v:.1f}", (rlb_v, y), xytext=(7, 0),
                    textcoords="offset points", ha="left", va="center",
                    fontsize=7, color=RLB_COLOR, clip_on=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evald", required=True,
                    help="the 4_evalD dir (contains 1_inform/ and 2_redun/)")
    ap.add_argument("--out", required=True,
                    help="output path stem (writes .png and .pdf)")
    args = ap.parse_args()

    data = [load_species(args.evald, sp_dir) for _, sp_dir in SPECIES]
    labels = [lab for lab, _ in SPECIES]
    n = len(SPECIES)
    ys = [n - 1 - i for i in range(n)]  # index 0 (Z.mays) at the top

    plt.rcParams.update({"font.size": 8, "axes.linewidth": 0.8})
    fig, axes = plt.subplots(1, 4, sharey=True, figsize=(11.2, 3.7))

    # Panel 1 -- coverage dumbbell
    ax = axes[0]
    draw_dumbbell(ax, ys, data)
    style_axis(ax, (6, 100), [20, 40, 60, 80], "Genome coverage (%)")

    # Panel 2 -- redundancy dot-strip (no gold)
    ax = axes[1]
    draw_strip(ax, ys, data, "redun", gold=False)
    style_axis(ax, (-0.6, 21.5), [0, 5, 10, 15, 20],
               "In-library redundancy (%)")

    # Panel 3 -- Unknown dot-strip (faint gold)
    ax = axes[2]
    draw_strip(ax, ys, data, "unknown", gold=True)
    style_axis(ax, (-2, 66), [0, 20, 40, 60], "Unknown (%)")

    # Panel 4 -- library size dot-strip (no gold)
    ax = axes[3]
    draw_strip(ax, ys, data, "size", gold=False)
    style_axis(ax, (-2, 58), [0, 20, 40], "Library size (Mb)")

    # shared species rows on the leftmost panel only
    axes[0].set_ylim(-0.6, n - 0.4)
    axes[0].set_yticks(ys)
    axes[0].set_yticklabels(labels, fontsize=9, fontstyle="italic",
                            color="#222222")

    # compact shared legend at the bottom
    handles = [
        Line2D([0], [0], marker="o", linestyle="none", markersize=8,
               markerfacecolor=RLB_COLOR, markeredgecolor="white",
               markeredgewidth=0.5, label="RLB (repair_cluster)"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=7,
               markerfacecolor=BEST_GRAY, markeredgecolor="white",
               markeredgewidth=0.5, label="Best single de-novo tool"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=6,
               markerfacecolor=OTHER_GRAY, markeredgecolor="none",
               label="Other de-novo tool"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=6.5,
               markerfacecolor=GOLD, markeredgecolor="white",
               markeredgewidth=0.4, label="Curated (Public)"),
    ]
    fig.legend(handles=handles, ncol=4, frameon=False, loc="lower center",
               bbox_to_anchor=(0.5, -0.01), fontsize=8, handletextpad=0.4,
               columnspacing=1.6)

    fig.text(0.008, 0.985, "Dimension D  |  Library-level efficiency",
             ha="left", va="top", fontsize=10, fontweight="bold",
             color="#222222")

    fig.tight_layout(rect=[0, 0.06, 1, 0.93])
    fig.subplots_adjust(wspace=0.22)

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    fig.savefig(args.out + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(args.out + ".pdf", bbox_inches="tight")
    print(f"[OK] wrote {os.path.abspath(args.out)}.png / .pdf")


if __name__ == "__main__":
    main()
