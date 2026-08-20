#!/usr/bin/env python3
"""SI figure for dimension E (BM_HiTE): the three row-blocks that stay in the
Supplementary Material after the gold-side de-novo+RLB block is moved to main
Figure 4.

Lineage: verbatim copy of ../plot_moduleE_byside.py (palette, tier order,
count labels, y-scale rule) with three changes only
  1. only 3 of the 4 row-blocks are drawn,
  2. bare panel letters A/B/C are drawn explicitly (the source figure drew none),
  3. the page is laid out at a fixed 170 mm text width (manual add_axes,
     no tight_layout, no bbox_inches="tight"), and the y ticks use the same
     compact k/M formatter as the in-bar labels so that six-digit tick text
     cannot run into the neighbouring species column.

Block mapping (source Fig_moduleE_combined_allspecies -> this figure)
  source block 1  gold . de novo + RLB   -> REMOVED (goes to main Figure 4C)
  source block 2  gold . 2x2 ablation    -> new (A)
  source block 3  test . de novo + RLB   -> new (B)
  source block 4  test . 2x2 ablation    -> new (C)

Reads only ../1_data/<sp>/evalE_recovery_tiers.tsv. No recompute.
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Liberation Sans"]
matplotlib.rcParams["axes.unicode_minus"] = False
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
DATADIR = os.path.join(os.path.dirname(HERE), "1_data")
OUTDIR = HERE
OUTSTEM = "Fig_SI_BM_HiTE_remaining3"

SPECIES = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
           "Oryza_sativa", "Zea_mays"]

# ---- style, unchanged from plot_moduleE_byside.py -------------------------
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

ROW_CORE = ("de novo + RLB",
            ["HiTE", "EDTA", "RM2", "repair_cluster"],
            {"repair_cluster": "RLB"})
ROW_ABL = ("2×2 ablation",
           ["repair_cluster", "repair_nocluster", "norepair_cluster", "norepair_nocluster"],
           {"repair_cluster": "full", "repair_nocluster": "rep",
            "norepair_cluster": "clu", "norepair_nocluster": "raw"})
ROWS = [ROW_CORE, ROW_ABL]

# the three blocks kept, in order -> letters (A)(B)(C)
BLOCKS = [
    ("A", "gold", ROW_ABL, "Recall (gold side) — 2×2 ablation"),
    ("B", "test", ROW_CORE, "Precision (test side) — de novo + RLB"),
    ("C", "test", ROW_ABL, "Precision (test side) — 2×2 ablation"),
]

# 2026-08-19: the two-line suptitle at the top has been removed; METHOD_LINE /
# FS_TITLE / FS_METHOD are kept for the record and are no longer drawn.
METHOD_LINE = ("reciprocal length-coverage overlap "
               "(r = |Q∩R| / max(|Q|,|R|); tiers at 0.80 / 0.95 / 0.99)")

# ---- page geometry, inches (170 mm text width) ----------------------------
MM = 1.0 / 25.4
FIG_W = 170.0 * MM
MARGIN_L = 0.50
MARGIN_R = 0.06
COL_GAP = 0.22
TITLE_H = 0.08   # 2026-08-19: was 0.50, the height of the two-line suptitle; with the suptitle gone only top whitespace remains
HEADER_H = 0.24
SPTITLE_H = 0.16
PANEL_H = 1.80
XLAB_H = 0.34
BLOCK_GAP = 0.10
LEGEND_H = 0.30

FS_TITLE = 8.0
FS_METHOD = 6.4
FS_LETTER = 9.0
FS_HEADER = 7.2
FS_SPECIES = 7.0
FS_XTICK = 6.0
FS_YTICK = 5.5
FS_YLAB = 6.5
FS_SEG = 4.6
FS_LEGEND = 6.5
SEG_MIN_FRAC = 0.03


def _fmt_count(n):
    n = int(n)
    if n >= 1_000_000:
        return "%.2fM" % (n / 1e6)
    if n >= 1_000:
        return "%.1fk" % (n / 1e3)
    return str(n)


def _ytick(v, _pos):
    v = float(v)
    if v <= 0:
        return "0"
    if v >= 1e6:
        return "%.1fM" % (v / 1e6)
    if v >= 1e3:
        return "%.0fk" % (v / 1e3)
    return "%d" % v


def _read_species_tsv(d):
    p = os.path.join(d, "evalE_recovery_tiers.tsv")
    if not os.path.isfile(p):
        return None
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _col_ymax(species_list, side):
    """Per-species y-max shared across BOTH library rows of that side.

    Identical to the source script, ROWS still holds both rows, so the bar
    heights match Fig_moduleE_combined_allspecies exactly.
    """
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
            if v > 0 and v >= SEG_MIN_FRAC * tot:
                ax.text(xi, bottoms[xi] + v / 2.0, _fmt_count(v), ha="center",
                        va="center", fontsize=FS_SEG,
                        color=TIER_TEXTCOLOR[tier], zorder=4)
        bottoms = [b + v for b, v in zip(bottoms, vals)]
    ax.set_ylim(0, ymax * 1.06)
    ax.set_xticks(range(len(xs)))
    ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=FS_XTICK)
    ax.tick_params(axis="y", labelsize=FS_YTICK, length=2, pad=1.5)
    ax.tick_params(axis="x", length=2, pad=1.0)
    ax.yaxis.set_major_formatter(FuncFormatter(_ytick))
    ax.margins(x=0.04)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    ax.spines["bottom"].set_zorder(10)
    return len(xs)


def build(species_list):
    nsp = len(species_list)
    nblk = len(BLOCKS)
    bands = [HEADER_H + (SPTITLE_H if bi == 0 else 0.0) for bi in range(nblk)]
    fig_h = (TITLE_H
             + sum(bands)
             + nblk * (PANEL_H + XLAB_H)
             + (nblk - 1) * BLOCK_GAP
             + LEGEND_H)
    fig = plt.figure(figsize=(FIG_W, fig_h))

    panel_w = (FIG_W - MARGIN_L - MARGIN_R - (nsp - 1) * COL_GAP) / nsp
    ymax = {"gold": _col_ymax(species_list, "gold"),
            "test": _col_ymax(species_list, "test")}

    counts = []
    block_top = fig_h - TITLE_H
    for bi, (letter, side, (rlabel, libs_order, display), header) in enumerate(BLOCKS):
        panel_bottom = block_top - bands[bi] - PANEL_H
        n_in_block = []
        for ci, (name, rows) in enumerate(species_list):
            left = MARGIN_L + ci * (panel_w + COL_GAP)
            ax = fig.add_axes([left / FIG_W, panel_bottom / fig_h,
                               panel_w / FIG_W, PANEL_H / fig_h])
            n_in_block.append(
                _draw_panel(ax, rows, side, libs_order, display, ymax[side][ci]))
            if bi == 0:
                ax.set_title(name.replace("_", " "), fontsize=FS_SPECIES,
                             style="italic", pad=2.0)
            if ci == 0:
                ax.set_ylabel("fragments (count)", fontsize=FS_YLAB, labelpad=2.0)
        counts.append((letter, side, rlabel, len(species_list), n_in_block))

        y_head = (block_top - 0.09) / fig_h
        fig.text(0.004, y_head, letter, fontsize=FS_LETTER,
                 fontweight="bold", ha="left", va="center", color="#222222")
        # 2026-08-19: the panel description text has been removed (the information lives in the figure caption); header is still kept in BLOCKS for the record

        block_top = panel_bottom - XLAB_H - BLOCK_GAP

    # 2026-08-19: the light grey separator line between A and B (#BBBBBB, lw=0.7) has been removed
    handles = [Patch(facecolor=TIER_COLORS[t], label=TIER_LEGEND[t])
               for t in TIER_NAMES]
    fig.legend(handles=handles, loc="lower center", ncol=len(TIER_NAMES),
               frameon=False, fontsize=FS_LEGEND,
               bbox_to_anchor=(0.5, 0.2 / fig_h))

    # 2026-08-19: the two-line suptitle at the top (Dimension E ... / METHOD_LINE)
    # has been removed; the method description belongs in Methods and the figure caption.
    return fig, fig_h, counts


def main():
    species_list = []
    for s in SPECIES:
        rows = _read_species_tsv(os.path.join(DATADIR, s))
        if rows is None:
            raise SystemExit("ERROR: missing evalE_recovery_tiers.tsv for %s" % s)
        species_list.append((s, rows))

    fig, fig_h, counts = build(species_list)
    pdf = os.path.join(OUTDIR, OUTSTEM + ".pdf")
    png = os.path.join(OUTDIR, OUTSTEM + ".png")
    fig.savefig(pdf)
    fig.savefig(png, dpi=500)
    plt.close(fig)

    print("OK wrote %s" % pdf)
    print("OK wrote %s" % png)
    print("size: %.1f mm x %.1f mm" % (FIG_W * 25.4, fig_h * 25.4))
    for letter, side, rlabel, nsp, nbar in counts:
        print("panel (%s): side=%s row=%s n_species=%d bars_per_species=%s"
              % (letter, side, rlabel, nsp, nbar))


if __name__ == "__main__":
    main()
