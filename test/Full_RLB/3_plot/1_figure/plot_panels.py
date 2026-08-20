#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Drawing functions for the seven panels. Assembly is handled by plot_figures.py.

How the panels map onto the sections of the RLB evaluation report (the caption should state
that this figure IS a visualisation of the report):
  A <- report 1. Global Pool Summary
  B <- report 2. Active Repair & Tag Distribution
  C <- the Key Structural Elements table of report 3. Tool-Specific Quality Profiling
  D-F  zebrafish SINE audit (results from 2_check_SINE of this project)
  G    cross-species SINE accuracy (results from 4_SINE_multispecies)

★ The argument: for zebrafish the gold standard IS the Repbase zebrafish library itself, so
  the public libraries are not an independent yardstick here
  (Repbase self-hits are an identity; 10 of the 15 Dfam entries are all but identical to the
  gold standard).
  Hence D/E show only the three de novo tools and draw no public-library reference line at all.
  Here the gold standard supplies only a length prior (164-590 bp) and an identity call --
  never a ranking score.
"""
import os
from collections import defaultdict

import numpy as np
from matplotlib.ticker import NullLocator

from plot_style import (SRC_ORDER, SRC_COLOR, DENOVO_ORDER,
                        TAG_ORDER, TAG_COLOR,
                        BUCKET_ORDER, BUCKET_COLOR, BUCKET_LABEL,
                        XS_SPECIES, XS_LATIN, XS_SRC, XS_SKIP,
                        GREY_TXT, fmt_med, read_tsv)

CLASSES_SHOWN = ["DNA", "LTR", "LINE", "SINE", "RC", "tRNA", "Unknown"]
SINE_MAX_PRIOR = 600      # measured upper bound of true gold-standard SINEs is 590 bp, rounded to 600 as the prior ceiling
GOLD_LO, GOLD_HI = 164, 590
MIN_SEG_FRAC = 0.085      # panel A: minimum segment width (as a fraction of xlim) that can still fit the in-segment number

# panel E: p9/p10 cover the three evaluable species; the main figure shows the zebrafish case
PANEL_SPECIES = "Zebrafish"
# ★ CUT / NOHIT_COLS are no longer used by the current panel_E (they belong to the scatter
#   version). They are kept here because both plot_panel_E_alt_scatter.py and
#   check_panelE_data.py import these two values from this module; deleting them would break
#   the alternative rendering and the data self-check along with it.
# Both reference lines are set to 0.50, the same values as SINE_FRAC_CUT / GOLD_COV_CUT in classify_sine.py
CUT = 0.50
NOHIT_COLS = 2            # in the scatter version the off-axis strip is laid out in two columns

# panel E stacked bars
E_BAR_H = 0.55            # bar height, same value as panels A/B
E_XMAX = 1.0              # upper xlim = the data region itself. Since the two lines of text at
                          # the right of each row were removed on 2026-08-18 there is no margin
                          # left, so the bars fill the axes box (which lets more counts fit inside segments)
E_SEG_FS = 6.2            # font size of the in-segment counts, same value as panel A
E_SEG_PAD_PT = 1.3        # blank space left on each side of an in-segment count (points)
DIGIT_EM = 0.556          # advance width of a Liberation Sans digit (em); measured at 3.45 pt for 6.2 pt type

# ★ 2026-08-18 panel G no longer reads 4_SINE_multispecies/6_summary/summary_by_species.tsv:
#   that table is the **five-bucket** version from before E_truncated was split out, and it
#   contradicts the six-bucket p10 used by panel (E) of the same figure
#   (zebrafish HiTE is 83.9% in (G) but 77.4% in (E) -- the difference being exactly the 2
#   entries in bucket E).
#   Panels (E) and (G) now both feed on p10_buckets6_sine.tsv.


def load(datadir):
    d = {}
    for k in ["p1_source_composition", "p2_diag_tags", "p3_class_composition",
              "p4_length_by_class", "p5_sine_lengths", "p6_base_fate",
              "p7_buckets", "p8_filter_scenarios"]:
        d[k[:2]] = read_tsv(os.path.join(datadir, k + ".tsv"))
    # These two get explicit keys: with k[:2], p10 would collide with p1
    d["p9"] = read_tsv(os.path.join(datadir, "p9_scatter2d_sine.tsv"))
    d["p10"] = read_tsv(os.path.join(datadir, "p10_buckets6_sine.tsv"))
    return d


def _txt_on(color):
    """White text on dark fills, dark text on light fills."""
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return "#333333" if (0.299 * r + 0.587 * g + 0.114 * b) > 150 else "white"


def _stack_h(ax, ypos, fracs, colors, height=0.6):
    left = 0.0
    for f, c in zip(fracs, colors):
        if f > 0:
            ax.barh(ypos, f, left=left, height=height, color=c, edgecolor="none")
        left += f


# --------------------------------------------------------------------------
def panel_A(ax, D):
    """Source composition: merged library vs final library."""
    rows = [r for r in D["p1"] if r["source"] != "TOTAL"]
    stages = [("merged", "Evaluation pool"), ("final", "Final library")]
    for i, (stage, label) in enumerate(stages):
        sub = {r["source"]: int(r["n_seq"]) for r in rows if r["stage"] == stage}
        total = sum(sub.values())
        left = 0
        for s in SRC_ORDER:
            n = sub.get(s, 0)
            if n:
                ax.barh(i, n, left=left, height=0.55, color=SRC_COLOR[s], edgecolor="none")
                # The criterion uses width relative to xlim, not relative to that row's total;
                # otherwise the small segments of a short row would have no room for their number.
                # Threshold = 4 digits at 6.2 pt is about 14 pt, and A's axes width measures
                # 166 pt -> 0.085, plus 1 pt of slack. Setting it too low causes trouble: at
                # 0.062 the final library's 1816/1918 crowd onto the axis line and onto the
                # neighbouring segment, and read as "18161918".
                if n / 20500.0 > MIN_SEG_FRAC:
                    ax.text(left + n / 2, i, "%d" % n, ha="center", va="center",
                            fontsize=6.2, color=_txt_on(SRC_COLOR[s]))
            left += n
        # The n= label is placed just outside the right of the axes in axes coordinates, so xlim
        # does not have to reserve margin for it and the coloured segments gain roughly 24% in width
        ax.text(1.015, i, "n = %s" % format(total, ","),
                transform=ax.get_yaxis_transform(), va="center",
                fontsize=6.8, color=GREY_TXT)
    ax.set_yticks(range(len(stages)))
    ax.set_yticklabels([s[1] for s in stages], fontsize=7)
    ax.set_xlim(0, 20500)
    ax.set_xticks([0, 5000, 10000, 15000, 20000])
    ax.set_xticklabels(["0", "5k", "10k", "15k", "20k"])
    ax.set_xlabel("Sequences")
    ax.invert_yaxis()
    handles = [ax.barh(0, 0, color=SRC_COLOR[s], label=s) for s in SRC_ORDER]
    ax.legend(handles=handles, ncol=5, loc="upper center",
              bbox_to_anchor=(0.5, -0.30), handlelength=0.9, columnspacing=1.0)


def panel_B(ax, D):
    """Composition of the five diagnostic tags.

    ★ The two blocks of text giving the confidence index and the measured repair rate have been
      moved off the figure (they are results, not figure elements, so they belong in the text /
      caption); xlim is therefore pulled back to 0-1 with no margin on the right.
    """
    tools = ["HiTE", "EDTA", "RM2"]
    info = {}
    for r in D["p2"]:
        info.setdefault(r["tool"], {})[r["diag_tag"]] = int(r["n"])
        info[r["tool"]]["_tot"] = int(r["n_tool_total"])
    for i, t in enumerate(tools):
        tot = info[t]["_tot"]
        fr = [info[t].get(k, 0) / tot for k in TAG_ORDER]
        _stack_h(ax, i, fr, [TAG_COLOR[k] for k in TAG_ORDER], height=0.55)
    ax.set_yticks(range(len(tools)))
    ax.set_yticklabels(["%s\n(n=%s)" % (t, format(info[t]["_tot"], ",")) for t in tools],
                       fontsize=7)
    ax.set_xlim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "25", "50", "75", "100"])
    ax.set_xlabel("Sequences (%)")
    ax.invert_yaxis()
    handles = [ax.barh(0, 0, color=TAG_COLOR[k], label=k) for k in TAG_ORDER]
    ax.legend(handles=handles, ncol=3, loc="upper center",
              bbox_to_anchor=(0.5, -0.30), handlelength=0.9, columnspacing=1.0)


def panel_C(ax, D):
    """Sequence-length distribution per TE class, the five sources side by side. The SINE group is highlighted.

    C carries its own source legend (placed in the blank space inside the top of the axes rather
    than borrowing A's).
    """
    by = defaultdict(list)
    for r in D["p4"]:
        by[(r["class"], r["source"])].append(int(r["length"]))

    width, gap = 0.16, 0.30
    xt, xl = [], []
    sine_span = None
    for ci, cls in enumerate(CLASSES_SHOWN):
        base = ci * (5 * width + gap)
        xt.append(base + 2 * width)
        xl.append(cls)
        if cls == "SINE":
            sine_span = (base - width * 0.6, base + 4.6 * width)
            # ymax is pulled back to the axes fraction matching 3e4 (the upper bound of the spine),
            # otherwise the highlight block would run underneath the legend at the top
            ax.axvspan(sine_span[0], sine_span[1], ymax=0.822,
                       color="#F2C14E", alpha=0.13, zorder=0)
        for si, s in enumerate(SRC_ORDER):
            v = by.get((cls, s), [])
            if not v:
                continue
            bp = ax.boxplot([v], positions=[base + si * width], widths=width * 0.82,
                            patch_artist=True, showfliers=False, whis=(5, 95),
                            medianprops=dict(color="#222222", linewidth=0.8),
                            boxprops=dict(linewidth=0.5, edgecolor="#555555"),
                            whiskerprops=dict(linewidth=0.5, color="#777777"),
                            capprops=dict(linewidth=0.5, color="#777777"))
            bp["boxes"][0].set_facecolor(SRC_COLOR[s])
    ax.set_yscale("log")
    # Blank space at the top for the built-in legend (the data only reach ~2e4); the spine and the
    # ticks both stop below 3e4 so that no empty axis is left exposed
    ax.set_ylim(50, 1.2e5)
    ax.set_yticks([1e2, 1e3, 1e4])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.spines["left"].set_bounds(50, 3.0e4)
    ax.set_ylabel("Sequence length (bp)")
    ax.set_xticks(xt)
    ax.set_xticklabels(xl)
    ax.set_xlim(-0.4, len(CLASSES_SHOWN) * (5 * width + gap) - gap + 0.1)
    # The length prior holds only for SINEs, so this line is drawn only over the SINE cell rather
    # than spanning the whole panel
    ax.plot(sine_span, [SINE_MAX_PRIOR, SINE_MAX_PRIOR], color="#C0453A",
            linewidth=0.9, linestyle="--", zorder=2)
    ax.text(sine_span[1] + 0.04, SINE_MAX_PRIOR, "600 bp",
            va="center", fontsize=6.2, color="#C0453A")
    ax.tick_params(axis="x", length=0)
    handles = [ax.barh(0, 0, color=SRC_COLOR[s], label=s) for s in SRC_ORDER]
    ax.legend(handles=handles, ncol=5, loc="upper center",
              bbox_to_anchor=(0.5, 0.99), handlelength=0.9, columnspacing=1.4)


def panel_D(ax, D):
    """Entry-by-entry scatter of SINE lengths for the three de novo tools, overlaid with the
    gold-standard length band and the 600 bp prior line.

    ★ The two public-library columns have been removed (in zebrafish they are not an independent
      yardstick); the gold-standard length band (green band) and the 600 bp line must be kept --
      they are figure elements that supply a length prior, not a ranking score. The range spanned
      by the band goes in the caption; no text for it on the figure itself.
    """
    rng = np.random.default_rng(0)
    by = defaultdict(list)
    for r in D["p5"]:
        by[r["source"]].append(int(r["length"]))
    n = len(DENOVO_ORDER)
    ax.axhspan(GOLD_LO, GOLD_HI, color="#5BA053", alpha=0.11, zorder=0)
    for i, s in enumerate(DENOVO_ORDER):
        v = np.array(by.get(s, []), dtype=float)
        if not len(v):
            continue
        x = i + rng.uniform(-0.16, 0.16, len(v))
        ax.scatter(x, v, s=7, color=SRC_COLOR[s], alpha=0.85, linewidths=0.3,
                   edgecolors="#444444", zorder=3)
        med = float(np.median(v))
        ax.plot([i - 0.28, i + 0.28], [med, med], color="#222222", linewidth=1.1, zorder=4)
        # Placed inside the top of the axes (get_xaxis_transform: x in data coordinates, y in axes
        # coordinates) so it does not float outside the axes and get misread as a number belonging
        # to the panel above
        ax.text(i, 0.975, fmt_med(med), transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=6.2, color=GREY_TXT)
    ax.text(-0.52, 0.975, "median", transform=ax.get_xaxis_transform(),
            ha="left", va="top", fontsize=5.8, color="#8A8A8A")
    ax.axhline(SINE_MAX_PRIOR, color="#C0453A", linewidth=0.7, linestyle="--", zorder=2)
    ax.text(-0.52, SINE_MAX_PRIOR * 1.18, "600 bp", ha="left", va="bottom",
            fontsize=6.0, color="#C0453A")
    ax.set_yscale("log")
    ax.set_ylim(40, 3.3e4)
    ax.set_yticks([1e2, 1e3, 1e4])
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_xticks(range(n))
    ax.set_xticklabels(["%s\n(%d)" % (s, len(by.get(s, []))) for s in DENOVO_ORDER],
                       fontsize=6.8)
    ax.set_ylabel("SINE-labelled length (bp)")
    ax.tick_params(axis="x", length=0)


def panel_E(ax, D):
    """Horizontal six-bucket stacked bars for SINEs, one row per de novo tool.
    ★ No public-library reference band of any kind.

    Each row is stretched to 100% and cut into six segments following BUCKET_ORDER:
    complete -> truncated -> overextended (two of them) -> misclassified -> unresolved, i.e.
    "right" on the far left and "most badly wrong" on the far right. The lengths of the green
    segments of the three rows can therefore be compared directly across rows. The segment order
    is exactly the same as in panel (B) of the companion figure.

    ★ Four hard constraints; do not touch them when editing the figure:
      1. Only the three de novo tools are drawn; Repbase / Dfam are excluded (see the argument in
         the module header). Here the gold standard serves only as an identity criterion, never
         as a figure element.
      2. The segment order IS BUCKET_ORDER; do not reorder by the magnitudes within each row --
         once reordered, same-coloured segments no longer line up across the three rows and the
         cross-row comparison is gone.
      3. In-segment counts follow the same rule as pitfall 2 of panel A: the criterion is "can
         this segment fit these digits" (the segment's actual width in points against the digits'
         actual width in points), not "what fraction of this row it takes up"; if it does not
         fit, nothing is written.
      4. ★ 2026-08-18, decided by the user: only in-segment counts remain on the panel. The
         "n = " at the right of each row, the per-bucket count strings (of the
         "24·2·0·0·4·1" kind), and the whole-panel counts after the legend keys have all been
         removed -- once assembled into the main figure, those were set too small to read.
         The counts for the buckets that cannot fit inside a segment are instead carried by the
         SI table `table_six_bucket_counts_20260818.{md,tsv}`. Panel (B) of the companion figure
         gets the same treatment.
         ★ The caption must be updated to match: the old sentence "counts are given by the line
         at the right of each row" no longer holds.
    """
    cnt, tot = defaultdict(int), defaultdict(int)
    for r in D["p10"]:
        if r["species"] == PANEL_SPECIES and r["source"] in DENOVO_ORDER:
            cnt[(r["source"], r["bucket"])] = int(r["n"])
            tot[r["source"]] += int(r["n"])

    # Actual width in points of the bar region (the 0-1 data span); the axes width is set by
    # GridSpec and is 166.5 pt in both products
    span_pt = (ax.get_position().width * ax.figure.get_figwidth() * 72.0) / E_XMAX

    for i, s in enumerate(DENOVO_ORDER):
        left = 0.0
        for k in BUCKET_ORDER:
            n = cnt[(s, k)]
            if n == 0:
                continue
            f = n / float(tot[s])
            ax.barh(i, f, left=left, height=E_BAR_H, color=BUCKET_COLOR[k],
                    edgecolor="none")
            need = len("%d" % n) * DIGIT_EM * E_SEG_FS + 2 * E_SEG_PAD_PT
            if f * span_pt >= need:
                ax.text(left + f / 2, i, "%d" % n, ha="center", va="center",
                        fontsize=E_SEG_FS, color=_txt_on(BUCKET_COLOR[k]))
            left += f

    ax.set_yticks(range(len(DENOVO_ORDER)))
    ax.set_yticklabels(DENOVO_ORDER, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlim(0, E_XMAX)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticklabels(["0", "25", "50", "75", "100"])
    # The bottom spine covers only the 0-1 span (E_XMAX is now 1.0, the same width as the axes box;
    # this line is kept in case a margin is reintroduced later)
    ax.spines["bottom"].set_bounds(0, 1.0)
    ax.set_xlabel("SINE-labelled sequences (%)")
    ax.xaxis.set_label_coords(0.5 / E_XMAX, -0.185)
    # The legend proxy bars are given an explicit height; the default 0.8 would push ylim upwards
    # and the three rows would no longer be centred
    handles = [ax.barh(0, 0, height=E_BAR_H, color=BUCKET_COLOR[k],
                       label=BUCKET_LABEL[k])
               for k in BUCKET_ORDER]
    # Six keys in 3 columns x 2 rows, occupying the same footprint as the scatter version's legend
    # so that no extra row of height is used
    ax.legend(handles=handles, ncol=3, loc="upper left", fontsize=6.2,
              bbox_to_anchor=(-0.02, -0.26), handlelength=0.9,
              labelspacing=0.32, columnspacing=0.8, borderpad=0.0)


def panel_F(ax, D):
    """Gain and cost of five filtering scenarios (the 88 entries from EDTA+RM2).

    The tick labels keep only the shorthand for the rule itself; the "length cap" sense is carried
    by the <= sign. The sample size n = 88 and the interpretation of "gain/cost" go in the caption.
    The <= is U+2264, verified to be present in Liberation Sans.
    """
    order = ["no_filter", "drop_all_SINE", "len_cap_1000", "len_cap_800", "len_cap_600"]
    label = {"no_filter": "none", "drop_all_SINE": "drop all",
             "len_cap_1000": "≤1000 bp", "len_cap_800": "≤800 bp",
             "len_cap_600": "≤600 bp"}
    rows = {r["scenario"]: r for r in D["p8"] if r["group"] == "EDTA+RM2"}
    w = 0.36
    for i, sc in enumerate(order):
        r = rows[sc]
        rm = int(r["n_false_sine_removed"])
        lost = int(r["n_true_sine_lost"])
        ax.bar(i - w / 2, rm, width=w, color="#4E9E5B", edgecolor="none")
        ax.bar(i + w / 2, lost, width=w, color="#C0453A", edgecolor="none")
        ax.text(i - w / 2, rm + 1.5, "%d" % rm, ha="center", fontsize=6.2, color="#3F7A38")
        ax.text(i + w / 2, lost + 1.5, "%d" % lost, ha="center", fontsize=6.2,
                color="#C0453A" if lost else GREY_TXT)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([label[s] for s in order], fontsize=6.8)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Sequences")
    ax.set_xlabel("Filtering rule")
    handles = [ax.bar(0, 0, color="#4E9E5B", label="false SINE removed"),
               ax.bar(0, 0, color="#C0453A", label="true SINE lost")]
    ax.legend(handles=handles, ncol=2, loc="upper center",
              bbox_to_anchor=(0.5, 1.16), handlelength=0.9, columnspacing=1.2)
    ax.tick_params(axis="x", length=0)


def panel_G(ax, D):
    """Cross-species SINE accuracy: four sources x three species.

    ★ Two hard honesty constraints; do not touch them when editing the figure:
      1. No bar is drawn when n=0 (no output != zero accuracy); the cell is labelled "no output"
         vertically;
      2. Dfam is not drawn for zebrafish (10 of its 15 entries are all but identical to the gold
         standard, i.e. self-hits); the cell is labelled "omitted" vertically.
    The two vertical labels keep only the short wording; the explanations of "why the cell is
    empty" (self-hits / differences in classification scheme) and of maize and fruit fly being
    non-evaluable all go in the caption -- no footer is hung on the figure any more.

    ★ 2026-08-15, third round of revisions, three changes:
      1. Bars are uniformly opaque (the former pale alpha=0.42 bars for n < 20 have been dropped).
         Small sample size is instead carried by the n printed on top of each bar, and the caption
         must state that the three cells with n < 20 are indicative only.
      2. Each bar labels its own source at 45 degrees below the x axis.
      3. The species name has moved directly above each bar group (into the space at the top freed
         by dropping the legend); since the source is now labelled bar by bar, the colour legend
         has been dropped.

    ★ 2026-08-18 the data source was switched to p10 (the same table as panel (E)). The definition
      of the metric is unchanged: bar height = the fraction of that source's six-bucket total that
      falls in A_true_SINE, and the n on top of the bar = the sum over the six buckets. The old
      source was the five-bucket version, so two panels of one figure reported two different
      accuracies -- a figure contradicting itself. The n values are identical cell by cell to the
      old source; the only changes are zebrafish HiTE (0.839 -> 0.774) and RM2 (0.062 -> 0.042),
      the differences falling entirely into E_truncated.
    """
    cnt, tot = defaultdict(int), defaultdict(int)
    for r in D["p10"]:
        cnt[(r["species"], r["source"], r["bucket"])] = int(r["n"])
        tot[(r["species"], r["source"])] += int(r["n"])
    step, w = 0.215, 0.19
    xt = []
    for ci, sp in enumerate(XS_SPECIES):
        for j, s in enumerate(XS_SRC):
            x = ci + (j - 1.5) * step
            xt.append(x)
            if (sp, s) in XS_SKIP:
                # The slot is left empty but labelled, so the reader does not take it for an
                # omission; the reason (self-hits) is given in the caption
                ax.text(x, 0.035, "omitted", rotation=90, ha="center",
                        va="bottom", fontsize=5.6, color="#8A8A8A")
                continue
            n = tot[(sp, s)]
            if n == 0:
                # ★ No output is left blank; drawing a 0% bar would be read as "accuracy is zero"
                ax.text(x, 0.035, "no output", rotation=90, ha="center",
                        va="bottom", fontsize=5.6, color="#8A8A8A")
                continue
            v = cnt[(sp, s, "A_true_SINE")] / float(n)
            ax.bar(x, v, width=w, color=SRC_COLOR[s], edgecolor="none")
            ax.text(x, v + 0.03, "%d" % n, ha="center", fontsize=5.8, color=GREY_TXT)
    # The species names sit inside the top of the axes: y in axes fraction plus va="top", so this
    # number does not have to be adjusted whenever ylim is raised
    for ci, sp in enumerate(XS_SPECIES):
        ax.text(ci, 0.995, XS_LATIN[sp], transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=7.5)
    # Ticks changed to one cell per bar, with the source labelled at 45 degrees;
    # rotation_mode="anchor" aligns the right end of the label with the centre of the bar --
    # without it, at 45 degrees the whole label shifts right by half a character and would point
    # at the neighbouring bar
    ax.set_xticks(xt)
    ax.set_xticklabels(XS_SRC * len(XS_SPECIES), fontsize=6.2,
                       rotation=45, ha="right", rotation_mode="anchor")
    ax.set_xlim(-0.5, len(XS_SPECIES) - 0.5)
    # Blank space at the top for the species names (it used to be for the legend, and needs less
    # height than the legend did: 1.30 -> 1.18)
    ax.set_ylim(0, 1.18)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_yticklabels(["0", "25", "50", "75", "100"])
    ax.spines["left"].set_bounds(0, 1.0)
    ax.set_ylabel("SINE calls confirmed\nas true SINE (%)")
    ax.tick_params(axis="x", length=0, pad=1.5)
