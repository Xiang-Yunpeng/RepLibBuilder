#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SI Figure S9: two-panel merged figure for the clustering threshold T*.

(A) Number of gold-standard families recovered per species under the three clustering settings
                                                    = source figure Fig_Tstar_recovery_new.pdf
(B) Trade-off between family recovery completeness and residual in-library redundancy
                                                    = source figure Fig_Tstar_tradeoff_new.pdf

The source script
0_threshold_select/redo_flynn_Tstar/plot_tstar_reverify.py is a top-level
script that draws everything end to end (it has no draw function, and merely
importing it writes files, overwriting the source PDFs). This script therefore
**copies** its data literals and plotting sections and adapts them here; it
neither imports nor modifies the source script.

The assembly follows 9_main_figure/make_fig4.py: create a 170 mm wide Figure,
split it into 2 SubFigures (of unequal height), and let each row draw itself
into its own host. Vector throughout.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")

WORK = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
        "/test/Model_Organism/Work/2_eval")
MAIN = os.path.join(WORK, "9_main_figure")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "FigS9_Tstar_merged.pdf")

sys.path.insert(0, MAIN)
import fig4_style as S                      # noqa: E402

S.apply_rc()                                # lock Liberation Sans + pdf.fonttype=42
import matplotlib.pyplot as plt             # noqa: E402

# ---------------- layout constants (in inches) ----------------
ROW_A_H = 2.42                              # 0.32 in taller than a Figure 4 row (2.10): extra strip at the top for the row tag
ROW_B_H = 4.20
FIG_W = S.ROW_W_IN                          # 170 mm
FIG_H = ROW_A_H + ROW_B_H                   # the two rows abut; inter-row whitespace is carried by each row's own top/bottom margins
                                            # (add_subfigure's hspace would be split across the two cells,
                                            #  which makes the actual SubFigure height != ROW_*_H and breaks the aspect lock)

A_TOP = 0.800                               # top of the (A) row axes (leaves room for the row tag + species name + the "gold" line)
A_BOTTOM = 0.190                            # slanted tick labels + legend
B_TOP_PAD = 0.22                            # whitespace for the (B) row tag
B_BOT_PAD = 0.30                            # xlabel + tick labels
B_AXES_ASPECT = 1.2622                      # = w/h measured on the source Fig2 axes; locked so it is not squashed

# ---------------- data (copied from plot_tstar_reverify.py) ----------------
GREEN, YELLOW, ORANGE = "#4E9E5B", "#F2C14E", "#E8743B"
CANDS = ["no_cluster", "strat_80-95-95", "strat_80-80-80"]
CAND_LBL = ["no-cluster", "80-95-95", "80-80-80"]
TIERS = [("Perfect", GREEN, "white"), ("Good", YELLOW, "#333"), ("Present", ORANGE, "#333")]

SP = [
    ("A. thaliana", 31189, {"no_cluster": (128, 788, 438), "strat_80-80-80": (119, 755, 432), "strat_80-95-95": (120, 764, 432)}),
    ("D. rerio", 2641, {"no_cluster": (1238, 175, 423), "strat_80-80-80": (1175, 201, 453), "strat_80-95-95": (1205, 184, 442)}),
    ("D. melanogaster", 165, {"no_cluster": (36, 29, 39), "strat_80-80-80": (36, 25, 42), "strat_80-95-95": (36, 27, 40)}),
    ("O. sativa", 2627, {"no_cluster": (898, 252, 630), "strat_80-80-80": (836, 269, 663), "strat_80-95-95": (859, 261, 654)}),
    ("Z. mays", 1477, {"no_cluster": (335, 138, 545), "strat_80-80-80": (291, 131, 578), "strat_80-95-95": (309, 126, 574)}),
]
REDUN = {
    "A. thaliana": {"no_cluster": 17.06, "strat_80-80-80": 2.13, "strat_80-95-95": 5.56},
    "D. rerio": {"no_cluster": 17.83, "strat_80-80-80": 3.58, "strat_80-95-95": 9.57},
    "D. melanogaster": {"no_cluster": 18.30, "strat_80-80-80": 0.78, "strat_80-95-95": 7.37},
    "O. sativa": {"no_cluster": 14.38, "strat_80-80-80": 3.13, "strat_80-95-95": 7.03},
    "Z. mays": {"no_cluster": 15.32, "strat_80-80-80": 1.41, "strat_80-95-95": 6.66},
}
CCOL = {"no_cluster": "#8C8C8C", "strat_80-80-80": GREEN, "strat_80-95-95": ORANGE}
CNAME = {"no_cluster": "no-cluster", "strat_80-80-80": "80-80-80 (T*)", "strat_80-95-95": "80-95-95"}


def draw_A(host):
    """Row (A): 5 species x 3 clustering settings, each bar stacking Perfect/Good/Present."""
    gs = host.add_gridspec(1, len(SP),
                           left=S.LEFT,
                           right=S.RIGHT,
                           top=A_TOP,
                           bottom=A_BOTTOM,
                           wspace=S.WSPACE)
    fig, axes = host, [host.add_subplot(gs[0, i]) for i in range(len(SP))]
    for ax, (disp, tot, d) in zip(axes, SP):
        top = max(sum(v) for v in d.values())
        for xi, cand in enumerate(CANDS):
            vals = d[cand]
            bottom = 0
            for (name, col, tc), v in zip(TIERS, vals):
                ax.bar(xi, v,
                       bottom=bottom,
                       width=0.72,
                       color=col,
                       edgecolor="white",
                       linewidth=0.4,
                       zorder=3)
                if v >= max(6, 0.04 * sum(vals)):
                    ax.text(xi, bottom + v / 2.0, "{:,}".format(v), ha="center", va="center",
                            fontsize=S.FS_INBAR, color=tc, zorder=4)
                bottom += v
            ax.text(xi, bottom + 0.015 * top, "{:,}".format(sum(vals)), ha="center", va="bottom",
                    fontsize=S.FS_INBAR, fontweight="bold", color="#333", zorder=4)
        ax.set_xticks(range(len(CANDS)))
        ax.set_xticklabels(CAND_LBL, rotation=30, ha="right", rotation_mode="anchor")
        ax.set_ylim(0, top * 1.13)
        ax.yaxis.set_major_formatter(plt.FuncFormatter(S.intfmt))
        ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5, integer=True))
        S.tidy(ax)
        ax.set_title(disp, fontsize=S.FS_SPTITLE, style="italic", pad=8.5)
        ax.text(0.5, 1.012, "gold {:,}".format(tot), transform=ax.transAxes,
                ha="center", va="bottom", fontsize=S.FS_TICK, color="#555")

    axes[0].set_ylabel("Recovered gold families (count)", fontsize=S.FS_YLABEL, labelpad=2)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, c, _ in TIERS]
    fig.legend(handles, [t[0] for t in TIERS],
               loc="lower center",
               ncol=3,
               bbox_to_anchor=(0.52, 0.004),
               fontsize=S.FS_LEGEND,
               columnspacing=1.6,
               handlelength=1.1,
               handleheight=1.1,
               handletextpad=0.5,
               frameon=False)
    S.row_tag(fig, "A")
    return fig


def draw_B(host):
    """Row (B): a single scatter; small points = individual species, large points = candidate means.
    The axes aspect ratio is locked to the value measured on the source figure."""
    ah = ROW_B_H - B_TOP_PAD - B_BOT_PAD
    aw = ah * B_AXES_ASPECT
    left = (FIG_W - aw) / 2.0 / FIG_W
    gs = host.add_gridspec(1, 1,
                           left=left,
                           right=1.0 - left,
                           top=1.0 - B_TOP_PAD / ROW_B_H,
                           bottom=B_BOT_PAD / ROW_B_H)
    ax = host.add_subplot(gs[0, 0])

    rets = []
    for disp, tot, d in SP:
        ncl_pg = sum(d["no_cluster"][:2])
        for cand in CANDS:
            ret = 100.0 * sum(d[cand][:2]) / ncl_pg
            rets.append(ret)
            ax.scatter(REDUN[disp][cand], ret,
                       s=18,
                       color=CCOL[cand],
                       alpha=0.5,
                       edgecolor="none",
                       linewidth=0,
                       zorder=3)
    for cand in CANDS:
        xs = [REDUN[disp][cand] for disp, _, _ in SP]
        ys = [100.0 * sum(d[cand][:2]) / sum(d["no_cluster"][:2]) for _, _, d in SP]
        mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
        ax.scatter(mx, my,
                   s=100,
                   marker="o",
                   color=CCOL[cand],
                   edgecolor="white",
                   linewidth=0.8,
                   zorder=5)
        ax.annotate(CNAME[cand], (mx, my),
                    textcoords="offset points",
                    xytext=(5, 5),
                    fontsize=S.FS_YLABEL,
                    fontweight="bold",
                    color="#333",
                    zorder=6)

    ax.set_xlim(-0.8, max(max(v.values()) for v in REDUN.values()) + 2.2)
    ax.set_ylim(min(rets) - 1.2, 102.0)
    ax.set_xlabel("Residual in-library redundancy %  (lower = leaner)",
                  fontsize=S.FS_YLABEL, labelpad=2)
    ax.set_ylabel("Perfect+Good retention vs no-cluster %  (higher = better recovery)",
                  fontsize=S.FS_YLABEL, labelpad=2)
    S.tidy(ax)
    ax.tick_params(axis="x", length=2, width=0.5)
    ax.margins(x=0)
    S.row_tag(host, "B")
    return host


def main():
    if FIG_H * S.MM > 225.0:
        raise SystemExit("ERROR: total height %.2f mm exceeds 225 mm" % (FIG_H * S.MM))
    fig = plt.figure(figsize=(FIG_W, FIG_H))
    gs = fig.add_gridspec(2, 1,
                          left=0.0, right=1.0, top=1.0, bottom=0.0,
                          height_ratios=[ROW_A_H, ROW_B_H],
                          hspace=0.0)
    draw_A(fig.add_subfigure(gs[0, 0]))
    draw_B(fig.add_subfigure(gs[1, 0]))
    fig.savefig(OUT)
    fig.savefig(OUT[:-4] + ".png", dpi=300)
    plt.close(fig)
    print("OK wrote %s  (%.2f x %.2f mm)" % (OUT, FIG_W * S.MM, FIG_H * S.MM))


if __name__ == "__main__":
    main()
