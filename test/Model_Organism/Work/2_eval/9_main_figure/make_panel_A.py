#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4, row (A): BM_RM2 (dimension A) family-level recovery, the three
de novo tools + RLB, as a single row.

Data source (the one and only correct set) =
    1_evalA/redo_flynn/2_score/<species>/dimA_long.tsv
i.e. the Flynn-aligned redo. This is the set used by main text [0030][0031]
and by Table S2.

CAUTION: 1_evalA/2_score/<species>/dimA_long.tsv is the [DEPRECATED] old
scoring run -- for rice, Perfect was 735 for HiTE and 1096 for RLB in the old
run versus 603 for HiTE and 836 for RLB in the new one; the two sets differ
substantially. This row mistakenly used the old set before 2026-08-19; that
has been corrected, and the old script is kept on file as
make_panel_A_olddata.py.

The plotting logic comes from 1_evalA/redo_flynn/plot_dimA_v1.py (final output
figures/A_v1_countstack.pdf). That output already contains only the core row
(5 species x 4 libraries) with no ablation row (ablation lives in
plot_dimA_v1_ablation.py), so here we import it and reuse its collect() reader
plus CATEGORIES / COLORS / TXT_COLOR / DISPLAY, changing only the layout to
Figure 4's 170 mm single-row size and its unified font sizes (the layout is
byte-for-byte the same as the old version).
"""
import os
import sys

EVALA_REDO = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
              "/test/Model_Organism/Work/2_eval/1_evalA/redo_flynn")
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "panels", "panel_A_BM_RM2_core.pdf")

LABEL_MIN_FRAC = 0.04          # at this small size, segments <4% cannot fit a 5 pt number (source script used 0.02)

sys.path.insert(0, EVALA_REDO)
import plot_dimA_v1 as A               # noqa: E402
sys.path.insert(0, HERE)
import fig4_style as S                  # noqa: E402

S.apply_rc()
import matplotlib.pyplot as plt         # noqa: E402


def draw(host=None):
    panels = A.collect()
    if len(panels) != 5:
        raise SystemExit("ERROR: expected 5 species, got %d" % len(panels))

    fig, axes = S.new_row(len(panels), bottom=0.135, host=host)
    for ax, (sp, libs, data, n_gold) in zip(axes, panels):
        x = list(range(len(libs)))
        bottoms = [0.0] * len(libs)
        for cat in A.CATEGORIES:
            h = [data[l][cat][0] for l in libs]
            ax.bar(x, h, bottom=bottoms, width=0.74, color=A.COLORS[cat],
                   edgecolor="none", label=cat, zorder=3)
            for i, (hh, bb) in enumerate(zip(h, bottoms)):
                if n_gold and hh / n_gold >= LABEL_MIN_FRAC:
                    ax.text(i, bb + hh / 2.0, "{:,}".format(int(hh)), ha="center",
                            va="center", fontsize=S.FS_INBAR,
                            color=A.TXT_COLOR[cat], zorder=4)
            bottoms = [b + v for b, v in zip(bottoms, h)]
        ax.set_xticks(x)
        ax.set_xticklabels([A.DISPLAY.get(l, l) for l in libs])
        ax.set_ylim(0, n_gold * 1.06)
        ax.yaxis.set_major_formatter(plt.FuncFormatter(S.intfmt))
        ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5, integer=True))
        S.tidy(ax)
        S.sp_title(ax, sp)

    axes[0].set_ylabel("Gold families (count)", fontsize=S.FS_YLABEL, labelpad=2)
    handles = [plt.Rectangle((0, 0), 1, 1, color=A.COLORS[c]) for c in A.CATEGORIES]
    fig.legend(handles, A.CATEGORIES, loc="lower center", ncol=4,
               bbox_to_anchor=(0.52, 0.004), fontsize=S.FS_LEGEND,
               columnspacing=1.6, handlelength=1.1, handleheight=1.1,
               handletextpad=0.5, frameon=False)
    S.row_tag(fig, "A")
    return fig


def main():
    S.save(draw(None), OUT)


if __name__ == "__main__":
    main()
