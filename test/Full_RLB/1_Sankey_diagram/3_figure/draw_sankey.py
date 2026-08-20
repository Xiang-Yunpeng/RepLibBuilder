#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""RLB namespace-convergence Sankey diagram - drawn by hand in pure matplotlib.

Left side:  the raw labels of each of the five sources (as written by the tool/database
            itself, before normalization)
Right side: the canonical Dfam labels after RLB normalization
Edge width: number of sequences; totals are conserved left to right (merged-library
            convention, i.e. before step2 redundancy removal)
            Both sides share one scale, so the same edge has equal width on the left and
            on the right (changed 2026-08-14; the old version fixed the right side at 37.5%)
No footnote inside the figure; the species name and the individual counts are carried by
the manuscript figure caption and main text (decided by the user 2026-08-14)

Colors and layout follow figure_restyle/workflow/draw_rlb_workflow.py and STYLE_SPEC.md.

Usage: python draw_sankey.py <species>
Runtime environment: conda repeat on qtp (matplotlib 3.10.9, no other dependencies)
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Liberation Sans", "DejaVu Sans"]

import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
AGG = os.path.join(os.path.dirname(HERE), "2_aggregate")
SPECIES = sys.argv[1] if len(sys.argv) > 1 else "Rice"

SRC_ORDER = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]
SRC_COLOR = {
    "Repbase": "#4C78A8",
    "Dfam": "#59A14F",
    "HiTE": "#EDC948",
    "EDTA": "#E15759",
    "RM2": "#76B7B2",
}
CLS_COLOR = {
    "DNA": "#4C78A8", "LTR": "#E8743B", "SINE": "#5BA053", "LINE": "#B279A2",
    "RC": "#EEB33B", "PLE": "#7EB7C9", "Retroposon": "#D66A8E",
    "Unknown": "#B9BDBD", "Other": "#D5D5D5",
}
CLS_ORDER = ["DNA", "RC", "LTR", "LINE", "SINE", "PLE", "Retroposon",
             "Satellite", "rRNA", "tRNA", "snRNA", "ARTEFACT", "Unknown", "Other"]

# canvas coordinate system: x 0-100, y 0-100
X_L, X_R = 26.0, 74.0     # left edge of the left and right node bars
BAR_W = 1.8               # node bar width
GAP_IN = 0.55             # gap between nodes within a group
GAP_GRP = 3.2             # gap between source groups
GAP_R = 0.9               # gap between right-side nodes
Y_TOP, Y_BOT = 97.0, 3.0


def cls_of(label):
    if label in ("Other", "Unknown"):
        return label
    return label.split("/")[0]


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, l.rstrip("\n").split("\t"))) for l in fh]


edges = read_tsv(os.path.join(AGG, f"sankey_{SPECIES}_edges.tsv"))
for e in edges:
    e["count"] = int(e["count"])
total = sum(e["count"] for e in edges)

nodes = read_tsv(os.path.join(AGG, f"sankey_{SPECIES}_nodes.tsv"))
n_merged = {}
for nd in nodes:
    key = (nd["side"], nd["source"], nd["label"])
    n_merged[key] = int(nd["n_merged_labels"])


def node_text(side, src, label, count):
    """Other must state how many label types were folded into it, otherwise readers
    will assume that part of the information was simply erased."""
    m = n_merged.get((side, src, label), 1)
    if label == "Other" and m > 1:
        return f"Other ({m} labels)  {count:,}"
    return f"{label}  {count:,}"

# ---- order of the left-side nodes: grouped by source, descending by count within a
#      group, Other at the bottom ----
left_tot = {}
for e in edges:
    k = (e["source"], e["left_label"])
    left_tot[k] = left_tot.get(k, 0) + e["count"]
left_order = []
for src in SRC_ORDER:
    items = [(k, v) for k, v in left_tot.items() if k[0] == src]
    items.sort(key=lambda x: (x[0][1] == "Other", -x[1]))
    left_order += [k for k, _ in items]

# ---- order of the right-side nodes: grouped by TE class, descending by count within a
#      group, Other at the bottom ----
right_tot = {}
for e in edges:
    right_tot[e["right_label"]] = right_tot.get(e["right_label"], 0) + e["count"]
right_order = sorted(
    right_tot,
    key=lambda r: (CLS_ORDER.index(cls_of(r)) if cls_of(r) in CLS_ORDER else 99,
                   -right_tot[r]))

# ---- assigning y coordinates ----
span = Y_TOP - Y_BOT
n_grp_gap = len(SRC_ORDER) - 1
left_gaps = (len(left_order) - len(SRC_ORDER)) * GAP_IN + n_grp_gap * GAP_GRP
right_gaps = (len(right_order) - 1) * GAP_R
# Both sides share one scale; otherwise the same edge is not equally wide on the two
# sides (the right side used to be fixed at 37.5%) and cross-side comparison is distorted.
# The left side has more nodes and its total gap is always larger than the right side's,
# so the min necessarily falls on the left: the left half of the figure is point for
# point identical to the old version.
scale = min((span - left_gaps) / total, (span - right_gaps) / total)
scale_l = scale_r = scale

left_y = {}
y = Y_TOP
prev_src = None
for k in left_order:
    if prev_src is not None:
        y -= GAP_GRP if k[0] != prev_src else GAP_IN
    h = left_tot[k] * scale_l
    left_y[k] = (y, h)
    y -= h
    prev_src = k[0]

right_y = {}
# the right column is shorter than the height available to the left column, so center it
# vertically
y = Y_TOP - (span - right_gaps - total * scale_r) / 2.0
for r in right_order:
    h = right_tot[r] * scale_r
    right_y[r] = (y, h)
    y -= h + GAP_R

# ---- arranging the edges within their own nodes: on the left order by target y, on the
#      right order by source y, so as to reduce crossings ----
lcur = {k: left_y[k][0] for k in left_order}
rcur = {r: right_y[r][0] for r in right_order}
edges.sort(key=lambda e: (left_order.index((e["source"], e["left_label"])),
                          right_order.index(e["right_label"])))
placed = []
for e in edges:
    lk = (e["source"], e["left_label"])
    h_l = e["count"] * scale_l
    y_l = lcur[lk]
    lcur[lk] -= h_l
    placed.append((e, lk, y_l, h_l))
# right side: within a given right-side node, order by left-side y from high to low
placed.sort(key=lambda p: (right_order.index(p[0]["right_label"]), -p[2]))
final = []
for e, lk, y_l, h_l in placed:
    r = e["right_label"]
    h_r = e["count"] * scale_r
    y_r = rcur[r]
    rcur[r] -= h_r
    final.append((e, lk, y_l, h_l, y_r, h_r))


def ribbon(ax, x0, y0, h0, x1, y1, h1, color, alpha):
    xm = (x0 + x1) / 2.0
    verts = [(x0, y0),
             (xm, y0), (xm, y1), (x1, y1),
             (x1, y1 - h1),
             (xm, y1 - h1), (xm, y0 - h0), (x0, y0 - h0),
             (x0, y0)]
    codes = [Path.MOVETO,
             Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.LINETO,
             Path.CURVE4, Path.CURVE4, Path.CURVE4,
             Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(verts, codes), facecolor=color,
                           edgecolor="none", alpha=alpha, zorder=2))


fig, ax = plt.subplots(figsize=(7.2, 10.0))
ax.set_xlim(0, 100)
ax.set_ylim(0, 100)
ax.axis("off")

for e, lk, y_l, h_l, y_r, h_r in final:
    ribbon(ax, X_L + BAR_W, y_l, h_l, X_R, y_r, h_r,
           SRC_COLOR[e["source"]], 0.45)

for k in left_order:
    y0, h = left_y[k]
    is_other = k[1] == "Other"
    ax.add_patch(Rectangle((X_L, y0 - h), BAR_W, h, facecolor=SRC_COLOR[k[0]],
                           edgecolor="none", alpha=0.45 if is_other else 1.0,
                           zorder=4))
    if h >= 0.50:
        ax.text(X_L - 0.9, y0 - h / 2, node_text("left", k[0], k[1], left_tot[k]),
                ha="right", va="center", fontsize=6.5,
                style="italic" if is_other else "normal",
                color="#555555" if is_other else "black", zorder=5)

for r in right_order:
    y0, h = right_y[r]
    is_other = r == "Other"
    ax.add_patch(Rectangle((X_R, y0 - h), BAR_W, h,
                           facecolor=CLS_COLOR.get(cls_of(r), "#9E9E9E"),
                           edgecolor="none", alpha=0.5 if is_other else 1.0,
                           zorder=4))
    ax.text(X_R + BAR_W + 0.9, y0 - h / 2, node_text("right", "", r, right_tot[r]),
            ha="left", va="center", fontsize=7.0,
            style="italic" if is_other else "normal",
            color="#555555" if is_other else "black", zorder=5)

# vertical color bar and group name for each source group
for src in SRC_ORDER:
    ks = [k for k in left_order if k[0] == src]
    top = left_y[ks[0]][0]
    bot = left_y[ks[-1]][0] - left_y[ks[-1]][1]
    ax.add_patch(Rectangle((X_L - 0.55, bot), 0.34, top - bot,
                           facecolor=SRC_COLOR[src], edgecolor="none", zorder=4))
    n = sum(left_tot[k] for k in ks)
    ax.text(X_L + BAR_W / 2, top + 0.55, f"{src}  n={n:,}",
            ha="center", va="bottom", fontsize=7.6, fontweight="bold",
            color=SRC_COLOR[src], zorder=5)

ax.text(X_L + BAR_W / 2, Y_TOP + 2.4, "Original labels",
        ha="center", va="bottom", fontsize=9.5, fontweight="bold")
ax.text(X_R + BAR_W / 2, Y_TOP + 2.4, "RLB standardized labels",
        ha="center", va="bottom", fontsize=9.5, fontweight="bold")

# Decided by the user 2026-08-14: no footnote inside the figure any more (species name,
# n, 629/503/109, statement of convention). That content is now carried by the manuscript
# figure caption and main text; the figure itself keeps only the two columns of nodes and
# the ribbons.

fig.savefig(os.path.join(HERE, f"Fig_sankey_{SPECIES}.png"),
            dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig(os.path.join(HERE, f"Fig_sankey_{SPECIES}.pdf"),
            bbox_inches="tight", facecolor="white")
print(f"Output: Fig_sankey_{SPECIES}.png / .pdf")
print(f"{len(left_order)} left-side nodes, {len(right_order)} right-side nodes, "
      f"{len(final)} edges, {total:,} sequences in total")
