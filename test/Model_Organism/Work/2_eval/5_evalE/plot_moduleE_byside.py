#!/usr/bin/env python3
"""Dimension E (BM_HiTE) figures REGROUPED BY SIDE.

Produces, from the existing 1_data/<sp>/evalE_recovery_tiers.tsv (no recompute):
  Fig_moduleE_gold_allspecies.{png,pdf}      Recall (gold side)   : row1 de novo+RLB, row2 2x2 ablation
  Fig_moduleE_test_allspecies.{png,pdf}      Precision (test side): row1 de novo+RLB, row2 2x2 ablation
  Fig_moduleE_combined_allspecies.{png,pdf}  BOTH sides stacked into ONE figure
        rows 1-2 = Recall (gold): de novo+RLB, ablation
        rows 3-4 = Precision (test): de novo+RLB, ablation

Pure re-layout of evalE.py cmd_plot_multi: identical tier palette, legend,
per-segment count labels. y-scale is shared per species column within a side so
the same library (RLB in the core row == full in the ablation row) renders at
the same height.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42          # editable vector text
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
DATADIR = os.path.join(HERE, "1_data")
PLOTDIR = os.path.join(HERE, "2_plotting")

SPECIES = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
           "Oryza_sativa", "Zea_mays"]

# ---- style, inlined verbatim from evalE.py (v2 soft palette) ---------------
TIER_NAMES = ["Perfect99", "Perfect95", "Good80", "Partial", "Missed"]
TIER_COLORS = {
    "Perfect99": "#4E9E5B", "Perfect95": "#8FC98D", "Good80": "#F2C14E",
    "Partial": "#E8743B", "Missed": "#C2C2C2",
}
TIER_LEGEND = {
    "Perfect99": "Perfect (r≥0.99)", "Perfect95": "Rough (r≥0.95)",
    "Good80": "Traditional (r≥0.80)", "Partial": "Partial (r<0.80)",
    "Missed": "Missed",
}
TIER_TEXTCOLOR = {
    "Perfect99": "white", "Perfect95": "#333333", "Good80": "#333333",
    "Partial": "#333333", "Missed": "#333333",
}

# (row ylabel, libs in order, key->display map)
ROW_CORE = ("de novo + RLB",
            ["HiTE", "EDTA", "RM2", "repair_cluster"],
            {"repair_cluster": "RLB"})
ROW_ABL = ("2×2 ablation",
           ["repair_cluster", "repair_nocluster", "norepair_cluster", "norepair_nocluster"],
           {"repair_cluster": "full", "repair_nocluster": "rep",
            "norepair_cluster": "clu", "norepair_nocluster": "raw"})
ROWS = [ROW_CORE, ROW_ABL]

SIDE_HEAD = {
    "gold": "Recall (gold side) — completeness of gold-element recovery",
    "test": "Precision (test side) — library annotations matched to gold",
}
METHOD_LINE = ("reciprocal length-coverage overlap "
               "(r = |Q∩R| / max(|Q|,|R|); tiers at 0.80 / 0.95 / 0.99)")


def _fmt_count(n):
    n = int(n)
    if n >= 1_000_000:
        return "%.2fM" % (n / 1e6)
    if n >= 1_000:
        return "%.1fk" % (n / 1e3)
    return str(n)


def _read_species_tsv(d):
    p = os.path.join(d, "evalE_recovery_tiers.tsv")
    if not os.path.isfile(p):
        return None
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _col_ymax(species_list, side):
    """Per-species (column) y-max shared across BOTH library rows on this side."""
    out = []
    for _name, rows in species_list:
        by = {(r["library"], r["side"]): r for r in rows}
        m = 0
        for _rl, libs, _d in ROWS:
            for l in libs:
                if (l, side) in by:
                    m = max(m, int(by[(l, side)].get("total", 0)))
        out.append(m or 1)
    return out


def _draw_panel(ax, rows, side, libs_order, display, ymax):
    ax.grid(False)
    by = {(r["library"], r["side"]): r for r in rows}
    xs = [l for l in libs_order if (l, side) in by]
    xlabels = [display.get(l, l) for l in xs]
    totals = [int(by[(l, side)].get("total", 0)) for l in xs]
    bottoms = [0.0] * len(xs)
    for tier in TIER_NAMES:
        vals = [float(by[(l, side)][tier]) for l in xs]
        ax.bar(range(len(xs)), vals, bottom=bottoms, color=TIER_COLORS[tier],
               width=0.72, edgecolor="none", zorder=3)
        for xi, v in enumerate(vals):
            tot = totals[xi] or 1
            if v > 0 and v >= 0.03 * tot:
                ax.text(xi, bottoms[xi] + v / 2.0, _fmt_count(v), ha="center",
                        va="center", fontsize=6.3, color=TIER_TEXTCOLOR[tier], zorder=4)
        bottoms = [b + v for b, v in zip(bottoms, vals)]
    ax.set_ylim(0, ymax * 1.06)
    ax.set_xticks(range(len(xs)))
    ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=8)
    ax.tick_params(axis="y", labelsize=7.5)
    ax.margins(x=0.04)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.spines["bottom"].set_zorder(10)


def _legend(fig, y):
    handles = [Patch(facecolor=TIER_COLORS[t], label=TIER_LEGEND[t]) for t in TIER_NAMES]
    fig.legend(handles=handles, loc="lower center", ncol=len(TIER_NAMES),
               frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, y))


def plot_side(side, species_list, out):
    nsp = len(species_list)
    fig, axes = plt.subplots(len(ROWS), nsp, figsize=(max(2.7 * nsp, 4), 7.4),
                             squeeze=False, sharey=False)
    ymax = _col_ymax(species_list, side)
    for ri, (rlabel, libs_order, display) in enumerate(ROWS):
        for ci, (name, rows) in enumerate(species_list):
            ax = axes[ri][ci]
            _draw_panel(ax, rows, side, libs_order, display, ymax[ci])
            if ri == 0:
                ax.set_title(name.replace("_", " "), fontsize=9, style="italic")
            if ci == 0:
                ax.set_ylabel(rlabel + "\nfragments (count)", fontsize=8.5)
    _legend(fig, -0.01)
    fig.suptitle("Dimension E — BM_HiTE  |  " + SIDE_HEAD[side] + "\n" + METHOD_LINE,
                 fontsize=10)
    fig.tight_layout(rect=(0, 0.045, 1, 0.95))
    _save(fig, out)


def plot_combined(species_list, out):
    nsp = len(species_list)
    # 4 rows: gold/core, gold/ablation, test/core, test/ablation
    panels = [("gold", ROW_CORE), ("gold", ROW_ABL),
              ("test", ROW_CORE), ("test", ROW_ABL)]
    ymax = {"gold": _col_ymax(species_list, "gold"),
            "test": _col_ymax(species_list, "test")}
    fig, axes = plt.subplots(len(panels), nsp, figsize=(max(2.9 * nsp, 4.5), 13.4),
                             squeeze=False, sharey=False)
    for ri, (side, (rlabel, libs_order, display)) in enumerate(panels):
        for ci, (name, rows) in enumerate(species_list):
            ax = axes[ri][ci]
            _draw_panel(ax, rows, side, libs_order, display, ymax[side][ci])
            if ri == 0:
                ax.set_title(name.replace("_", " "), fontsize=9, style="italic")
            if ci == 0:
                ax.set_ylabel("%s · %s\n(count)" % (side, rlabel), fontsize=7.6)
    fig.tight_layout(rect=(0.035, 0.035, 1, 0.955))
    # left-side block labels spanning each 2-row block (positions from axes bboxes)
    def block_center(r0, r1):
        top = axes[r0][0].get_position().y1
        bot = axes[r1][0].get_position().y0
        return (top + bot) / 2.0
    fig.text(0.006, block_center(0, 1), "Recall  (gold side)", rotation=90,
             va="center", ha="left", fontsize=12, fontweight="bold", color="#222222")
    fig.text(0.006, block_center(2, 3), "Precision  (test side)", rotation=90,
             va="center", ha="left", fontsize=12, fontweight="bold", color="#222222")
    # faint divider between the two side-blocks
    y_div = (axes[1][0].get_position().y0 + axes[2][0].get_position().y1) / 2.0
    fig.add_artist(plt.Line2D([0.04, 0.995], [y_div, y_div], color="#BBBBBB",
                              lw=0.8, zorder=0))
    _legend(fig, 0.004)
    fig.suptitle("Dimension E — BM_HiTE  |  bidirectional element recovery\n" + METHOD_LINE,
                 fontsize=11)
    _save(fig, out)


def _save(fig, out):
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    stem = out[:-4] if out.lower().endswith(".png") else out
    fig.savefig(stem + ".pdf", bbox_inches="tight")
    plt.close(fig)
    print("[byside] wrote %s and %s.pdf" % (out, stem))


def main():
    species_list = []
    for s in SPECIES:
        rows = _read_species_tsv(os.path.join(DATADIR, s))
        if rows is None:
            print("[WARN] missing evalE_recovery_tiers.tsv for %s" % s)
            continue
        species_list.append((s, rows))
    if not species_list:
        raise SystemExit("[byside] no species data found")
    plot_side("gold", species_list, os.path.join(PLOTDIR, "Fig_moduleE_gold_allspecies.png"))
    plot_side("test", species_list, os.path.join(PLOTDIR, "Fig_moduleE_test_allspecies.png"))
    plot_combined(species_list, os.path.join(PLOTDIR, "Fig_moduleE_combined_allspecies.png"))


if __name__ == "__main__":
    main()
