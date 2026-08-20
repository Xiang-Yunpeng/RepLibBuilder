#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""LINE companion figure (four panels).
Usage: plot_figure.py <0_data directory> <output directory>

How the panels map onto 5_check_LINE:
  A  LINE length box plots for five species x (gold standard + three de novo tools), four
     boxes side by side
  B  six-bucket stacked bars: one bar per de novo tool, stretched to 100%, six segments
     ★ the mirror image of main panel (E) -- there the largest segment is "over-extended",
       here it is "truncated"
  C  gold side, end-to-end recovery rate: given one true LINE, how completely does each
     source's library recover it
  D  cross-species truncation rate (five species x four sources)

★ Relation to the main figure (3_plot): the main figure tells the complete SINE story
  (over-extension) and this one tells the LINE story (truncation).
  The hook between the two figures is panel (C) of the main figure -- there the SINE cell and
  the LINE cell form a pair of anomalies pointing in opposite directions.
  Palette, fonts and rcParams all come from the symlinked plot_style.py, word for word
  identical to the main figure.

★ This figure does not repeat panels A/B/C of the main figure (library composition /
  diagnostic labels / per-class lengths), since those do not separate SINE from LINE.

★ bbox_inches="tight" is not used (it pushes the canvas past the text block); a fixed figsize
  plus hand-set margins are used instead.
"""
import os
import sys
from collections import defaultdict

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator

from plot_style import SRC_COLOR, GREY_TXT, read_tsv
from plot_style import fmt_med
from style_line import (DENOVO_ORDER, ALL_ORDER, BUCKET_ORDER, BUCKET_COLOR_LINE,
                        BUCKET_LABEL_LINE, XS_SPECIES, XS_LATIN, XS_SRC,
                        XS_GOLD_NA, GOLD_BAND, SC_SPECIES,
                        SB_BAR_H, SB_XMAX, SB_YLIM, SB_SEG_FS, SB_LEG_FS,
                        XA_ORDER, XA_STEP, XA_WIDTH, XA_YLIM, XA_YTICKS,
                        XA_SPINE_TOP, XA_N_FS, XA_SRC_FS, XA_GOLD_COLOR,
                        XA_GOLD_EDGE, XA_COPY_HATCH, XA_COPY_TXT, XA_COPY_Y,
                        XA_COPY_FS, XA_HATCH_LW,
                        seg_fits, seg_text_color)

WIDTH = 6.693      # 170 mm text block width, same as the main figure
HEIGHT = 4.80      # 121.9 mm


def load(datadir):
    d = {}
    for k in ["q1_line_lengths", "q2_buckets", "q3_gold_restore",
              "q4_xspecies", "q5_gold_stats", "q6_scatter2d", "q7_buckets6",
              "q8_gold_lengths"]:
        d[k[:2]] = read_tsv(os.path.join(datadir, k + ".tsv"))
    return d


def panel_A(ax, D):
    """Box plots of LINE entry length for five species x (gold standard + three de novo
    tools), four boxes side by side.

    ★ On 2026-08-19 this changed from "per-entry scatter of the three zebrafish sources" to
      five-species box plots. The reason is in the main text: the sentence "the direction of
      the bias on the LINE side is consistent across the five species" previously had no
      carrier in the figure -- of the four panels only (D) was cross-species, and (D) plots the
      truncation rate, not length.
    ★ Changed again on 2026-08-20: the gold standard went from a median dashed line to a **box**
      (the user's call), matching main panel (C) -- there the five sources are boxes side by
      side too, and the reference is not expressed through a different line style. The dashed
      line and its legend key were withdrawn along with it.

    ★ The box convention is word for word that of panel_C in the main figure (box = IQR, centre
      line = median, whiskers = 5th-95th percentile, no outliers drawn, logarithmic y axis), so
      all three figures measure length distributions with the same yardstick.

    ★ The layout geometry is exactly isomorphic with panel (D) (four items per group, same
      step/width, species names above each group, source labels at 45 degrees), so the two
      panels line up bar by bar when read one above the other -- but note that the first item
      in a group is not the same thing: here it is each species' own **gold-standard library**,
      in panel (D) it is **Dfam**.

    ★ The Arabidopsis gold-standard box is drawn white with hatching and annotated vertically as
      copy-level; see XA_COPY_HATCH in style_line.py.
    """
    import matplotlib as mpl
    mpl.rcParams["hatch.linewidth"] = XA_HATCH_LW

    by = defaultdict(list)
    for r in D["q6"]:
        by[(r["species"], r["source"])].append(int(r["qlen"]))
    for r in D["q8"]:
        # ★ Representative entries only. For consensus-library species there is one entry per
        #   family and all of them are representatives, so the values are identical to not
        #   filtering at all; Arabidopsis is a copy-level annotation (its 1447 entries come from
        #   only 12 families), where a representative = the longest copy of that family in the
        #   genome, i.e. 12 entries. The reduction rule lives in 0_data/make_gold_lengths.py,
        #   not on the plotting side.
        if r["is_rep"] != "YES":
            continue
        by[(r["species"], "gold")].append(int(r["gold_len"]))

    xt = []
    for ci, sp in enumerate(XS_SPECIES):
        for j, s in enumerate(XA_ORDER):
            x = ci + (j - 1.5) * XA_STEP
            xt.append(x)
            v = by.get((sp, s), [])
            if not v:
                continue
            bp = ax.boxplot([v], positions=[x], widths=XA_WIDTH,
                            patch_artist=True, showfliers=False, whis=(5, 95),
                            medianprops=dict(color="#222222", linewidth=0.8),
                            boxprops=dict(linewidth=0.5, edgecolor="#555555"),
                            whiskerprops=dict(linewidth=0.5, color="#777777"),
                            capprops=dict(linewidth=0.5, color="#777777"))
            box = bp["boxes"][0]
            if s != "gold":
                box.set_facecolor(SRC_COLOR[s])
            elif sp in XS_GOLD_NA:
                # Copy-level annotation: white fill + hatching, so it is told apart at a glance
                # from the gold-standard boxes of the other four species
                box.set_facecolor("white")
                box.set_edgecolor(XA_GOLD_EDGE)
                box.set_hatch(XA_COPY_HATCH)
                ax.text(x, XA_COPY_Y, XA_COPY_TXT, transform=ax.get_xaxis_transform(),
                        rotation=90, ha="center", va="bottom", fontsize=XA_COPY_FS,
                        color="#7A93B0")
            else:
                box.set_facecolor(XA_GOLD_COLOR)
                box.set_edgecolor(XA_GOLD_EDGE)
            # n is set vertically directly below the box. ★ Vertically, not horizontally: under
            #   the four-box layout the box spacing is only 2.6 mm, while the Arabidopsis
            #   gold-standard n = 1447 is four digits and does not fit horizontally (see XA_N_FS
            #   in style_line.py).
            #   Panel (D) excludes Arabidopsis, so the n of those three de novo tools has no
            #   other carrier anywhere in the figure and cannot be dropped.
            ax.text(x, 0.012, "%d" % len(v), transform=ax.get_xaxis_transform(),
                    rotation=90, ha="center", va="bottom", fontsize=XA_N_FS,
                    color=GREY_TXT)
        ax.text(ci, 0.995, XS_LATIN[sp], transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=6.2, linespacing=1.15)

    ax.set_yscale("log")
    ax.set_ylim(*XA_YLIM)
    ax.set_yticks(XA_YTICKS)
    ax.yaxis.set_minor_locator(NullLocator())
    ax.spines["left"].set_bounds(XA_YLIM[0], XA_SPINE_TOP)
    ax.set_ylabel("LINE-labelled length (bp)")
    ax.set_xlim(-0.5, len(XS_SPECIES) - 0.5)
    ax.set_xticks(xt)
    ax.set_xticklabels(XA_ORDER * len(XS_SPECIES), fontsize=XA_SRC_FS,
                       rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0, pad=1.5)


def panel_B(ax, D):
    """LINE six-bucket stacked bars: one bar per de novo tool, each stretched to 100%, six
    segments.

    Segment order = BUCKET_ORDER: complete -> truncated -> over-extended (origin unknown) ->
    over-extended (nested in another element) -> misclassified -> unresolved. ★ Word for word
    the order used in main panel (E); when the two figures are read together the segments must
    sit in matching positions.

    ★ This panel and main panel (E) are **two halves of one figure**: same bucket colours
      (inherited from the shared BUCKET_COLOR), same segment order, same set of short keys, and
      the same "count inside the segment + n at the right of the row + legend carrying
      panel-wide counts" treatment.
      What one looks for when reading them together is that **the largest segment moves**: on
      the SINE side the longest segment for EDTA/RM2 is "over-extended", on the LINE side it is
      "truncated" (EDTA 181/265 = 68.3%, RM2 200/271 = 73.8%), while for HiTE the longest is
      still "complete" (274/332 = 82.5%). That is the entire reason this companion figure
      exists.

    ★ The short key for the "complete" bucket reads true SINE in the main figure but
      full-length here, and the discrepancy is **deliberate**: "true LINE" would clash with the
      fact that the truncated ones are also true LINEs (the truncated bucket is defined exactly
      as correct element identity with incomplete length). Read README pitfall 7 before
      changing the wording.

    ★ Three hard constraints, each identical to main panel (E); do not touch them when editing
      the figure:
      1. Only the three de novo tools are drawn, Repbase / Dfam are left out. The zebrafish gold
         standard is the Repbase library itself (all 393 LINE entries hit themselves), so here
         the gold standard serves as a reference, not as a graphical element.
      2. Each bar is stretched to 100% on its own, and the denominator is **that tool's own
         number of LINE entries** (HiTE 332 / EDTA 265 / RM2 271), not the total across the
         three tools. These three n now appear only in the main text and on the scale of panel
         (A).
      3. An in-segment count is written "only if it fits", decided by seg_fits (computed from
         the actual segment width on paper) -- do not shrink the font or change the colour just
         to squeeze one in.
      4. ★ The user's decision on 2026-08-18: the panel keeps the in-segment counts only. The
         end-of-row "n = ", the per-bucket count string (things like "274·23·1·2·32·0") and the
         panel-wide counts after the legend keys are all removed -- once assembled into the
         production figure those are set too small to read. The counts of the buckets that do
         not fit inside their segment are carried instead by the SI table
         `table_six_bucket_counts_20260818.{md,tsv}`. Main panel (E) received the same treatment
         at the same time.
         ★ The caption needs to follow: the original sentence "counts are authoritative in the
         line at the lower right of each row" no longer holds.

    ★ On 2026-08-18 the panel went back from the 2D scatter to stacked bars (finalised by the
      user: stacking is clearer). The scatter version was lifted out verbatim into
      plot_panel_B_alt_scatter.py as a fallback; the earlier side-by-side strict/gold version is
      in 1_figure.bak_20260817/plot_figure.py. None of the three versions was deleted.
    """
    cnt, tot = defaultdict(int), defaultdict(int)
    for r in D["q7"]:
        if r["species"] != SC_SPECIES or r["source"] not in DENOVO_ORDER:
            continue
        cnt[(r["source"], r["bucket"])] = int(r["n"])
        tot[r["source"]] += int(r["n"])

    # Width of the data area (the 0-1 stretch) on paper, in points -- it decides whether a count
    # fits inside its segment
    data_pt = (ax.get_position().width * ax.figure.get_size_inches()[0]
               * 72.0 / SB_XMAX)

    for i, s in enumerate(DENOVO_ORDER):
        left = 0.0
        for b in BUCKET_ORDER:
            n = cnt[(s, b)]
            f = n / float(tot[s])
            if f > 0:
                ax.barh(i, f, left=left, height=SB_BAR_H,
                        color=BUCKET_COLOR_LINE[b], edgecolor="none", zorder=2)
                if seg_fits(n, f * data_pt):
                    ax.text(left + f / 2.0, i, "%d" % n, ha="center", va="center",
                            fontsize=SB_SEG_FS, zorder=3,
                            color=seg_text_color(BUCKET_COLOR_LINE[b]))
            left += f

    ax.set_yticks(range(len(DENOVO_ORDER)))
    ax.set_yticklabels(DENOVO_ORDER, fontsize=7)
    ax.set_ylim(*SB_YLIM)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, SB_XMAX)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "25", "50", "75", "100"])
    ax.tick_params(axis="x", pad=1.5)
    # Pull the spines back to the block the graphical elements occupy: the bottom spine stops at
    # 100% (SB_XMAX is now 1.0, i.e. the full width of the axes box), and the left spine stops at
    # the upper and lower edges of the three bars (above that is the legend's territory)
    ax.spines["bottom"].set_bounds(0, 1.0)
    ax.spines["left"].set_bounds(-SB_BAR_H / 2.0,
                                 len(DENOVO_ORDER) - 1 + SB_BAR_H / 2.0)
    # The x axis title is centred on the data area, not on the axes box, otherwise the whole
    # title sits too far right
    ax.set_xlabel("LINE-labelled sequences (%)", x=0.5 / SB_XMAX, labelpad=1.5)

    handles = [Line2D([], [], linestyle="none", marker="s", markersize=2.9,
                      markerfacecolor=BUCKET_COLOR_LINE[k], markeredgewidth=0,
                      label=BUCKET_LABEL_LINE[k])
               for k in BUCKET_ORDER]
    ax.legend(handles=handles, ncol=3, loc="upper center", fontsize=SB_LEG_FS,
              bbox_to_anchor=(0.5 / SB_XMAX, 1.005), handlelength=0.6,
              handletextpad=0.4, labelspacing=0.30, columnspacing=0.8,
              borderpad=0.0)


def panel_C(ax, D):
    """Gold side: given one true LINE, how completely can each source recover it.

    ★ This panel replaces panel F of the main figure (the benefit and the cost of the filtering
      scheme). F does not hold for LINE -- the SINE problem is over-extension, for which an
      upper length filter is a workable remedy; the LINE problem is truncation, and filtering
      out the short ones only discards data, it does not make an element complete. The remedy
      for truncation is extension or reconstruction, not filtering.
      This cell therefore asks about "degree of recovery" instead, which is where truncation
      actually lands.
    ★ All five sources are drawn here (public libraries included): the zebrafish Repbase is the
      self-hit identity (1.000), which in this panel serves exactly as the **scale** -- it marks
      where the "fully recovered" line lies.
    """
    rows = {r["source"]: r for r in D["q3"]}
    for i, s in enumerate(ALL_ORDER):
        r = rows[s]
        v = float(r["frac_full_of_all"])
        ax.bar(i, v, width=0.62, color=SRC_COLOR[s], edgecolor="none")
        # A fraction is labelled rather than a decimal: numerator and denominator are both
        # present, which is more self-explanatory than "0.043" and saves a separate line for n
        ax.text(i, v + 0.030, "%s/%s" % (r["n_full_restored"], r["n_gold_line"]),
                ha="center", fontsize=6.0, color=GREY_TXT)
    ax.set_xticks(range(len(ALL_ORDER)))
    ax.set_xticklabels(ALL_ORDER, fontsize=6.8)
    ax.set_xlim(-0.70, len(ALL_ORDER) - 0.30)
    ax.set_ylim(0, 1.15)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "25", "50", "75", "100"])
    ax.spines["left"].set_bounds(0, 1.0)
    # ★ The wording deliberately avoids "full-length": that term already denotes a different
    #   quantity in the legend of (B) -- there full-length is a query-side criterion (the body of
    #   the sequence itself is LINE and it covers >= 50% of its best gold LINE) with the number
    #   of sequences in the library as denominator, whereas this panel uses a gold-side criterion
    #   (a gold LINE is covered >= 80% by a single library sequence) with the 393 gold-standard
    #   LINEs as denominator. The two criteria differ in threshold, in denominator and in
    #   direction, and sharing a name would make readers think the figure contradicts itself
    #   (EDTA is 17.4% in (B) and 4.3% here).
    ax.set_ylabel("Gold-standard LINEs\nrecovered end-to-end (%)")
    ax.tick_params(axis="x", length=0, pad=1.5)


def panel_D(ax, D):
    """Cross-species truncation rate: five species x four sources. The style follows the
    redesigned panel G of the main figure (bars always opaque, species names above each bar
    group, sources labelled bar by bar at 45 degrees, no colour legend).

    ★ Three hard constraints on honesty:
      1. The Arabidopsis group draws no bars at all and is annotated vertically with
         "gold side N/A" -- TAIR10 is a copy-level annotation rather than a consensus library
         (median LINE only 302 bp), so coverage and length ratio cannot measure completeness in
         that species and anything drawn would be a fabricated number.
         The x tick labels of that group are greyed out as well, to set them apart from the four
         groups that do have data;
      2. ★ A true 0% must be drawn as a **zero stub flush with the baseline**, never left blank.
         Zebrafish Dfam is exactly 0% (not one of its 282 entries was judged truncated) -- that
         is the single most important negative control in this figure. Leaving it blank would
         collide with the "not evaluable" encoding of point 1 above, readers would inevitably
         read it as "data missing", and the conclusion would be weakened along with it;
      3. n < 20 and a thin reference set (the maize and fruit fly gold standards hold only 32/44
         LINE entries) do not change the appearance of a bar; they are declared by the n above
         the bar and by the caption, and are no longer encoded through opacity (main panel G has
         already dropped its faded bars on the same principle).
    """
    rows = {(r["species"], r["source"]): r for r in D["q4"]}
    step, w = 0.215, 0.19
    xt, na_idx = [], []
    for ci, sp in enumerate(XS_SPECIES):
        for j, s in enumerate(XS_SRC):
            x = ci + (j - 1.5) * step
            xt.append(x)
            r = rows[(sp, s)]
            if sp in XS_GOLD_NA:
                na_idx.append(len(xt) - 1)
                if j == 0:
                    ax.text(ci, 0.035, "gold side N/A", rotation=90, ha="center",
                            va="bottom", fontsize=5.6, color="#8A8A8A")
                continue
            n = int(r["n_line_seqs"])
            if n == 0:
                ax.text(x, 0.035, "no output", rotation=90, ha="center",
                        va="bottom", fontsize=5.6, color="#8A8A8A")
                continue
            v = float(r["frac_E_truncated"])
            # Zero stub: a true 0% is drawn as a short solid bar flush with the baseline, so that
            # "zero" stays visible and is kept distinct from "left blank"
            ax.bar(x, max(v, 0.010), width=w, color=SRC_COLOR[s], edgecolor="none")
            ax.text(x, max(v, 0.010) + 0.025, "%d" % n, ha="center",
                    fontsize=5.5, color=GREY_TXT)
    for ci, sp in enumerate(XS_SPECIES):
        ax.text(ci, 0.995, XS_LATIN[sp], transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=6.2, linespacing=1.15)
    ax.set_xticks(xt)
    ax.set_xticklabels(XS_SRC * len(XS_SPECIES), fontsize=5.8,
                       rotation=45, ha="right", rotation_mode="anchor")
    # The tick labels of the non-evaluable group are greyed out in the same grey as
    # "gold side N/A", showing that the whole group takes no part in the evaluation
    for i in na_idx:
        ax.get_xticklabels()[i].set_color("#8A8A8A")
    ax.set_xlim(-0.5, len(XS_SPECIES) - 0.5)
    # The data peak at 0.738, so ticks up to 75 are enough; the top margin goes to the species
    # names and the spine is pulled back into the data area
    ax.set_ylim(0, 1.00)
    ax.set_yticks([0, 0.25, 0.5, 0.75])
    ax.set_yticklabels(["0", "25", "50", "75"])
    ax.spines["left"].set_bounds(0, 0.75)
    ax.set_ylabel("LINE calls judged\ntruncated (%)")
    ax.tick_params(axis="x", length=0, pad=1.5)


def build(D):
    """Assembles the whole figure and returns (fig, {panel letter: ax}).

    ★ It is factored out for check_panelB.py: the verification script counts graphical elements
      and text straight off the ax built here, so it need not reproduce a copy of the layout
      parameters on the verification side (a copy would inevitably drift away from the plotting
      side).
    """
    fig = plt.figure(figsize=(WIDTH, HEIGHT))
    # The upper and lower blocks get a GridSpec each: below the two upper panels there have to be
    # x labels and an xlabel, while the lower row has to fit 45-degree slanted labels; the needs
    # differ, and one shared hspace would stretch the blank strip in the middle too wide.
    gs_top = GridSpec(1, 2, figure=fig, wspace=0.42,
                      left=0.115, right=0.980, top=0.955, bottom=0.575)
    gs_bot = GridSpec(1, 2, figure=fig, width_ratios=[0.40, 0.60], wspace=0.40,
                      left=0.115, right=0.980, top=0.462, bottom=0.078)

    axes = {}
    axes["A"] = fig.add_subplot(gs_top[0, 0]); panel_A(axes["A"], D)
    axes["B"] = fig.add_subplot(gs_top[0, 1]); panel_B(axes["B"], D)
    axes["C"] = fig.add_subplot(gs_bot[0, 0]); panel_C(axes["C"], D)
    axes["D"] = fig.add_subplot(gs_bot[0, 1]); panel_D(axes["D"], D)

    # ★ The panel letters use figure coordinates rather than the axes-relative coordinates of
    #   panel_letter: the y axis titles of (C)/(D) run to two lines and are wider than those of
    #   the upper row, so with relative coordinates the left edges of the letters in the two rows
    #   would differ by nearly 1 cm (measured).
    for letter, x, yy in (("A", 0.016, 0.978), ("B", 0.545, 0.978),
                          ("C", 0.016, 0.488), ("D", 0.545, 0.488)):
        fig.text(x, yy, letter, fontsize=9.0, fontweight="bold", va="top", ha="left")
    return fig, axes


def main():
    datadir, outdir = sys.argv[1], sys.argv[2]
    os.makedirs(outdir, exist_ok=True)
    fig, _ = build(load(datadir))
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(outdir, "Fig_LINE_truncation.%s" % ext),
                    dpi=300, facecolor="white")
    plt.close(fig)
    w, h = fig.get_size_inches()
    print("OK: Fig_LINE_truncation  %.3f x %.3f inch = %.1f x %.1f mm"
          % (w, h, w * 25.4, h * 25.4))


if __name__ == "__main__":
    main()
