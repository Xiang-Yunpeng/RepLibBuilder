#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 4, row (D): BM_RLB (dimension C), the classification-outcome
composition of the matched gold-standard families.

Source = 3_evalC/evalC_composition_all_species.py (final output
3_plotting/evalC_composition_all_species_core.pdf, --variant_set core
--as_counts). That output already contains only the core row (the ablation
figure is ..._ablation). Here we import it and reuse read_pairs / BUCKETS /
VARIANT_SETS / text_color, swapping in only Figure 4's 170 mm single-row
layout and font sizes. Counts mode is used: bar height = number of judgeable
matched families, so that both conclusions -- "RLB matches the largest number
of gold-standard families in 5/5 species" and "it still keeps high accuracy
over that larger matched set" -- can be read off the same row.
Data source: 3_evalC/2_classify/<species>/80/<tool>.pairs.tsv
"""
import os
import sys

EVALC = ("/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702"
         "/test/Model_Organism/Work/2_eval/3_evalC")
CLASSIFY_ROOT = os.path.join(EVALC, "2_classify")
TIER = "80"
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "panels", "panel_D_BM_RLB_core.pdf")

LABEL_MIN_FRAC = 4.5           # at this small size, segments <4.5% cannot fit a 5 pt number (source script used 3.0)

sys.path.insert(0, EVALC)
import evalC_composition_all_species as C    # noqa: E402
sys.path.insert(0, HERE)
import fig4_style as S                       # noqa: E402

S.apply_rc()
import numpy as np                           # noqa: E402
import matplotlib.pyplot as plt              # noqa: E402


def draw(host=None):
    tools = list(C.VARIANT_SETS["core"]["tools"])
    display = C.VARIANT_SETS["core"]["display"]
    species = [sp for sp in C.SP_LABEL
               if os.path.isdir(os.path.join(CLASSIFY_ROOT, sp, TIER))]
    if len(species) != 5:
        raise SystemExit("ERROR: expected 5 species, got %d" % len(species))
    C.strict_guard(CLASSIFY_ROOT, TIER, species, tools,
                   "{t}.pairs.tsv", display, True)

    fig, axes = S.new_row(len(species), bottom=0.20, host=host)
    x = np.arange(len(tools))
    for ax, sp in zip(axes, species):
        vals = {b[0]: [] for b in C.BUCKETS}
        totals = []
        for t in tools:
            c, nj = C.read_pairs(os.path.join(CLASSIFY_ROOT, sp, TIER,
                                              "%s.pairs.tsv" % t))
            totals.append(nj)
            for b, _lab, _col in C.BUCKETS:
                vals[b].append(c[b])
        bottom = np.zeros(len(tools))
        for b, lab, col in C.BUCKETS:
            v = np.array(vals[b], float)
            ax.bar(x, v, bottom=bottom, color=col, width=0.74,
                   label=lab, edgecolor="none", zorder=3)
            tc = C.text_color(col)
            for xi, vi, bi, tot in zip(x, v, bottom, totals):
                if vi <= 0 or not tot:
                    continue
                if 100.0 * vi / tot >= LABEL_MIN_FRAC:
                    ax.text(xi, bi + vi / 2.0, "{:,}".format(int(round(vi))),
                            ha="center", va="center", fontsize=S.FS_INBAR,
                            color=tc, zorder=4)
            bottom += v
        ax.set_ylim(0, (bottom.max() * 1.10) if bottom.max() else 1.0)
        ax.set_xticks(x)
        ax.set_xticklabels([display.get(t, t) for t in tools])
        ax.yaxis.set_major_formatter(plt.FuncFormatter(S.intfmt))
        ax.yaxis.set_major_locator(plt.MaxNLocator(nbins=5, integer=True))
        S.tidy(ax)
        S.sp_title(ax, sp)

    axes[0].set_ylabel("Matched gold families\n(judgeable)",
                       fontsize=S.FS_YLABEL, labelpad=2)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="lower center", ncol=3,
               bbox_to_anchor=(0.52, 0.004), fontsize=S.FS_LEGEND,
               columnspacing=1.3, handlelength=1.1, handleheight=1.1,
               handletextpad=0.5, frameon=False)
    S.row_tag(fig, "D")
    return fig


def main():
    S.save(draw(None), OUT)


if __name__ == "__main__":
    main()
