#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Constants specific to the LINE companion figure. rcParams and the palette are taken
unchanged from the main figure's plot_style.py (symlinked into this directory).

★ Do not change any colour value the main figure already defines here: plot_style.py is a
  symlink to the very same file under 3_plot/1_figure/, so editing it changes the main
  figure too. This file only **adds** constants that are specific to LINE.
"""
from plot_style import (SRC_COLOR, BUCKET_COLOR, GREY_TXT,   # noqa: F401 (re-exported for the panels)
                        CELL_SEP, fmt_med)                  # noqa: F401

# The three de novo tools. ★ Same reasoning as in the SINE case figure: the zebrafish gold
# standard is the Repbase library itself (all 393 LINE entries hit themselves, length ratio
# constant at 1.000), and Dfam is highly homologous to it, so neither is an independent
# yardstick.
DENOVO_ORDER = ["HiTE", "EDTA", "RM2"]

# The five sources (panel C draws the public libraries alongside as a scale, hence all five)
ALL_ORDER = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]

# Triage buckets: quality gradient best -> worst. E_truncated sits right after A because it
# is carved out of A.
BUCKET_ORDER = ["A_true_LINE", "E_truncated", "B2_overextended",
                "B1_chimeric", "C_mislabeled", "D_unresolved"]

# ★ All six bucket colours are **taken from the main figure's BUCKET_COLOR**, only the key
#   name changes (SINE -> LINE). It is written this way rather than by copying the colour
#   values so that the bucket colours of the two figures can never drift apart -- companion
#   panel (B) and main panel (E) are two isomorphic scatter plots that readers compare side
#   by side, and one bucket in two colours would be a serious defect.
#
# ★ The full story behind the 2026-08-17/18 recolouring of E_truncated (read this through
#   before changing it back):
#   the first version of this figure defined its own soft purple #B279A2 (= the parent
#   CLS_COLOR["LINE"]), on the grounds that the light blue #7EB7C9 is measurably almost the
#   same colour as SRC_COLOR["RM2"] #76B7B2 (RGB 126,183,201 vs 118,183,178, CIEDE2000 of
#   only 10.1), while panels (A) and (D) of this figure are coloured by source and RM2 is
#   exactly that teal -- one colour, two meanings. The 2026-08-17 round on the main figure
#   set E_truncated to #7EB7C9 and wrote it into the shared plot_style.py, so this figure had
#   to inherit it; on 2026-08-18 the user ruled it back to the soft purple, and the change was
#   made in that one place in the shared file, so both figures follow along and the
#   "same bucket, same colour across figures" rule still holds. The colour-difference check is
#   in 3_plot/1_figure/check_bucket_colors.py (the minimum CIEDE2000 of the new colour against
#   the other ten colours is 22.1).
BUCKET_COLOR_LINE = {
    "A_true_LINE": BUCKET_COLOR["A_true_SINE"],          # #4E9E5B green
    "E_truncated": BUCKET_COLOR["E_truncated"],          # #B279A2 soft purple, follows the main figure
    "B2_overextended": BUCKET_COLOR["B2_overextended"],  # #F2C14E yellow
    "B1_chimeric": BUCKET_COLOR["B1_chimeric"],          # #E8743B orange
    "C_mislabeled": BUCKET_COLOR["C_mislabeled"],        # #C0453A red
    "D_unresolved": BUCKET_COLOR["D_unresolved"],        # #C2C2C2 grey
}

# The legend carries short keys only; the full definitions go in the figure caption (same
# practice as BUCKET_LABEL in the main figure)
BUCKET_LABEL_LINE = {
    "A_true_LINE": "full-length",
    "E_truncated": "truncated",
    "B2_overextended": "fragment only",
    "B1_chimeric": "fragment in TE",
    "C_mislabeled": "no LINE",
    "D_unresolved": "no match",
}

# Cross-species panel: in the LINE version all five species are evaluable (the SINE version
# has only three, since the maize and fruit fly gold standards contain 0 SINE entries)
XS_SPECIES = ["Arabidopsis", "Rice", "Zebrafish", "Corn", "Fruitfly"]
XS_LATIN = {                       # italicised through mathtext
    "Arabidopsis": r"$\it{A.\ thaliana}$",
    "Rice": r"$\it{O.\ sativa}$",
    "Zebrafish": r"$\it{D.\ rerio}$",
    "Corn": r"$\it{Z.\ mays}$",
    # ★ The fruit fly must not be abbreviated to "D. melanogaster" -- D. rerio is already in
    #   the same figure and the two D. would be confused, so the genus is spelled out;
    #   spelled out on one line it overruns the right edge of the text block (measured), hence
    #   the two-line split.
    "Fruitfly": "$\\it{Drosophila}$\n$\\it{melanogaster}$",
}
XS_SRC = ["Dfam", "HiTE", "EDTA", "RM2"]

# ★ Species whose gold side is unusable: the gold standard is a copy-level annotation rather
#   than a consensus library, so coverage / length ratio cannot measure completeness.
#   The criterion has the same origin as gold_side_usable in 5_check_LINE/0_bin/summarize.py
#   (median gold-standard LINE < 500 bp) and, measured, only Arabidopsis triggers it
#   (median 302 bp). The species name is hard-coded here so the annotation can simply be left
#   blank at plotting time; on the data side the decision still rests on the column in
#   summary_by_species.tsv.
XS_GOLD_NA = {"Arabidopsis"}

SMALL_N = 20        # entry counts below this value are flagged as a small sample
GOLD_BAND = "#5BA053"   # gold-standard reference band (= same green as the band in main panel D)
PRIOR_LINE = "#C0453A"  # reference line (= same colour as the 600 bp line in the main figure)

# ---------------------------------------------------------------------------
# Constants for the six-bucket stacked bars in (B) (2026-08-18: finalised by the user,
# (B) reverted from the 2D scatter back to stacked bars).
# ★ Isomorphic with the new panel (E) of the main figure: same bucket colours, same segment
#   order (BUCKET_ORDER), same set of short keys.
#   This section holds "layout" parameters only -- bucket colours and short keys live above,
#   they are not duplicated here.
# ---------------------------------------------------------------------------
SB_BAR_H = 0.58        # bar height (as a fraction of the row pitch)

# ★ The data area occupies 1/SB_XMAX of the axes box. History: 1.19 -> 1.33 (to make room for
#   the two lines of text at the end of each row) -> on 2026-08-18 the user decided that both
#   end-of-row text lines be removed, so the reserved margin went with them and the value
#   returned to 1.0.
#   The data area consequently grew back from 129.5 pt to 172.2 pt, and more counts fit inside
#   their segments than at 1.33 -- some of the counts that were deleted have effectively come
#   back inside the segments.
SB_XMAX = 1.0

# ★ The top margin exists to make room for the bucket legend: this panel sits in the upper row,
#   and a legend placed outside the axes below would land straight on top of panel (D) in the
#   lower row (README pitfall 4; the first version collided exactly like that). Main panel (E)
#   sits in the lower row, so its legend hangs outside the axes; this is the only place where
#   the two panels must differ. ylim is already given in reverse order ("first row on top"), so
#   invert_yaxis is no longer called.
SB_YLIM = (2.45, -0.95)

SB_SEG_FS = 6.0        # counts inside the segments
SB_LEG_FS = 6.2        # bucket legend, same size as in main panel (E)
# ★ The two end-of-row lines (n and the per-bucket counts) were removed on 2026-08-18, and
#   their font-size and offset constants SB_N_FS / SB_CELL_FS / SB_ROW_DY_N / SB_ROW_DY_CELL /
#   SB_ROW_X were removed along with them.

# Whether a segment is wide enough to hold its count is decided from the actual width on paper
# (see seg_fits), not from a fixed proportional threshold -- the width of this panel's axes box
# is set by the GridSpec, so a fixed threshold would stop being accurate after a grid change.
SB_CHAR_W = 0.56       # digit width in Liberation Sans (em)
SB_PAD_EM = 0.50       # total padding on both sides of the number (em)


def seg_text_color(color):
    """Text colour for the numbers inside a segment: white on dark, dark on light."""
    r, g, b = (int(color[i:i + 2], 16) for i in (1, 3, 5))
    return "#333333" if (0.299 * r + 0.587 * g + 0.114 * b) > 150 else "white"


def seg_fits(n, seg_pt):
    """Whether a segment of width seg_pt (points) is wide enough to hold the count n."""
    return seg_pt >= (len(str(n)) * SB_CHAR_W + SB_PAD_EM) * SB_SEG_FS


# ---------------------------------------------------------------------------
# Constants for the 2D scatter version of (B). ★ The scatter version has been demoted to a
#   fallback (plot_panel_B_alt_scatter.py); these constants are now used by that script only
#   and are no longer referenced by the production figure, but **do not delete them** -- the
#   fallback figure has to be reproducible at any time.
#   ★ Aligned item by item with the old panel (E) of the main figure (panel_E in
#   plot_panels.py): same bucket colours, same pair of cutoffs at 0.50, tools distinguished by
#   marker shape, four quadrants with a pale wash plus four corner labels, no-hit entries all
#   moved out to a narrow band outside the axes. Wherever the main figure has a value, the same
#   value is used here.
# ---------------------------------------------------------------------------
# The two cutoff lines, both at 0.50. The values on the criterion side live in
#   5_check_LINE/0_bin/classify_line.py: LINE_FRAC_CUT = 0.50 (x axis),
#   GOLD_COV_CUT = 0.50 (y axis). Here they are merely drawn;
#   ★ this is not a second set of thresholds -- the value is hard-coded on the plotting side so
#   that the criterion script need not be imported, and it must follow whatever that side says.
CUT = 0.50

# The scatter shows one species only. ★ Consistent with (A) and (C) -- panels A, B and C of the
# companion figure are all zebrafish, the five species are left to (D).
SC_SPECIES = "Zebrafish"

# How many columns the no-hit band uses. The main figure arranges its 17 entries in 2 columns;
# the 50 entries here also use 2 columns (25 per column)
NOHIT_COLS = 2

# ★ Marker size and opacity are the **only** place where this panel does not copy the main
#   figure (which uses s=11 / alpha=0.85). The reason is an 8-fold difference in data density:
#   the upper plot of main panel (E) has 102 points, this panel has 818, of which 263 crowd into
#   the single cell at (x>0.95, y>0.95). Copying s=11 measurably produced a solid black blob in
#   which the marker shapes were no longer distinguishable.
#   Everything else (marker shape, edge colour, edge width, quadrants, narrow band) is identical
#   to the main figure.
SC_MARK_S = 6.0
SC_MARK_ALPHA = 0.55
SC_MARK_EDGE = "#3A3A3A"
SC_MARK_EDGE_W = 0.20

# Pale wash and corner labels of the four quadrants; the wash colour is the dominant bucket
# colour of that quadrant, and each alpha is copied from the quads of panel_E in the main figure
SC_QUAD_ALPHA = {"too long": 0.055, "on target": 0.075,
                 "off target": 0.170, "too short": 0.110}
SC_CUT_COLOR = "#BFBFBF"    # grey of the cutoff lines, same as the main figure
SC_NA_COLOR = "#8A8A8A"     # grey text of the corner labels and the band note, same as the main figure

# ★ No-hit entries (has_gold_hit=NO) are handled exactly as in main panel (E):
#   their y_gold_cov is NA and their x_self_frac is constant at 0.000, so neither coordinate is a
#   real value and plotting them would pile them all up at the origin. None of them therefore
#   enters the scatter area; they are drawn instead in a narrow band outside the axes on the
#   right, as open markers at equal spacing -- the equal spacing signals "this is a list, not a
#   set of coordinates", so do not replace it with jitter.
#   Zebrafish measures 50 such entries (HiTE 26 / EDTA 16 / RM2 8), all of them in either
#   C_mislabeled or D_unresolved, so the identity between the two right-hand quadrants and their
#   buckets is unaffected.


# ============================================== (A) five-species LINE length box plots
# ★ 2026-08-19: panel (A) changed from "per-entry scatter of the three zebrafish sources" to
#   "five-species length box plots". The reason is in the main text -- the sentence "the
#   direction of the bias on the LINE side is consistent across the five species" previously had
#   no carrier in the figure: of the four panels only (D) was cross-species, and (D) plots the
#   truncation rate, not length.
# ★ Changed again on 2026-08-20: the gold standard went from a single median dashed line to a
#   **box placed alongside the three de novo boxes** (the user's call), matching the practice of
#   main panel (C) -- there too the five sources are boxes side by side, and the reference is not
#   expressed through a different line style.
#   The layout geometry is therefore exactly isomorphic with panel (D): four items per group,
#   same step/width, source labels at 45 degrees.
#   The box convention is copied from main panel_C: box = IQR, centre line = median,
#   whiskers = 5th-95th percentile, no outliers drawn, logarithmic y axis.
XA_ORDER = ["gold", "HiTE", "EDTA", "RM2"]
XA_STEP = 0.215         # same value as in panel (D) (both panels have four items per group)
XA_WIDTH = 0.19         # same value as the bar width in panel (D)
XA_N_FS = 4.4           # font size of the n below each box. ★ Set vertically, not horizontally:
                        #   under the four-box layout the box spacing is only 2.6 mm, while the
                        #   Arabidopsis gold-standard n = 1447 is four digits; set horizontally
                        #   (4.6 pt) it needs 3.6 mm and would inevitably intrude on its
                        #   neighbour. Set vertically it takes only 1.6 mm.
                        #   The 4.6 -> 4.4 change was made while the Arabidopsis gold standard was
                        #   still the full set of 1447 entries (its lower whisker then reached
                        #   down to 43 bp). That group has since been reduced family-wise to 12
                        #   entries and its whisker floor has risen to 896 bp, so the lowest
                        #   whisker end in the figure is now zebrafish HiTE at 233 bp; there is
                        #   ample headroom, and the font size is left as it is.
XA_SRC_FS = 5.8         # font size of the 45-degree source labels, same as in panel (D)

# ★ The lower y limit is back at 60. Earlier on 2026-08-20 it had been dropped to 20 for the
#   43 bp lower whisker of the Arabidopsis gold standard (TAIR10 is a copy-level annotation:
#   258 of its 1447 entries are shorter than 100 bp, the shortest being 10 bp, and a lower limit
#   of 60 would have cut that whisker off entirely, which is a misrepresentation in a box plot).
#   That group has since been reduced family-wise to 12 representatives with a whisker floor at
#   896 bp, so the limit need not be lowered any more -- restoring 60 gave the other 19 boxes
#   back their original visual amplitude (at 20 they were squashed by about 15%).
#   The lowest whisker end across all 20 boxes is now zebrafish HiTE at 233 bp, and 60 leaves
#   plenty of room for the vertically set n below the boxes.
XA_YLIM = (60.0, 4.0e4)
XA_YTICKS = [1e2, 1e3, 1e4]
XA_SPINE_TOP = 2.0e4    # the left spine is pulled back into the data area: the top margin belongs
                        # to the species names and should not show a bare axis

# Colour of the gold-standard box. ★ The user's call on 2026-08-20: use the same blue as Repbase
#   in main panel (C) and in panel (C) of this figure (SRC_COLOR["Repbase"] = #4C78A8) rather than
#   a neutral grey. The advantage is that the gold-standard box of this panel visually echoes the
#   Repbase blue bar of panel (C) -- the zebrafish gold standard is Repbase in the first place.
#   ★ The cost has to be absorbed by the caption: the "gold standard" in this panel is **each
#   species' own public library** (zebrafish Repbase / Arabidopsis TAIR10 / rice rice7.0.0 /
#   maize Corn_TE02052020 / fruit fly MCTE), it is not Repbase in all five slots.
#   The caption already names the library per species; do not delete that sentence when editing it.
XA_GOLD_COLOR = "#4C78A8"
XA_GOLD_EDGE = "#4C78A8"    # the edge and hatching of the white Arabidopsis box use this colour so
                            # that it still reads as part of the "gold standard" series

# ★ The Arabidopsis gold-standard box must still be kept **visually distinct** from the other four
#   species: white fill + hatching + a vertically set annotation below the box.
#   After the family-wise reduction the two conventions have come close (both are now "one entry
#   per family"), but they are **still not the same quantity**: the other four libraries provide
#   manually curated family consensus sequences, whereas Arabidopsis provides the longest copy of
#   that family in the genome, which is a **lower-bound estimate** of the complete element length
#   -- a family with no near-full-length copy at all will be underestimated (measured: exactly the
#   case for the three families TA12 345 bp / ATLINE1_3A 896 bp / TSCL 1226 bp, while the
#   representative values of the other nine families fall between 4031 and 6843 bp).
#   The reduction rule is in 0_data/make_gold_lengths.py.
#   ★ Panel (D) handles the same species by **drawing no bars for the whole group**, because the
#   truncation rate there depends on the coverage-side criterion and simply cannot be measured;
#   this panel plots length, which is comparable after the reduction, so it is drawn. The two
#   treatments should not be unified.
XA_COPY_HATCH = "///"
XA_COPY_TXT = "longest copy"
XA_COPY_Y = 0.120       # start of the vertically set annotation (axes fraction). Placed in the
                        #   blank **below** that box: the whisker floor of 896 bp sits at axes
                        #   fraction 0.416 and the n below the box takes up to 0.087, so the whole
                        #   stretch in between is empty and holds 11.3 mm of vertical text; it is
                        #   only 1.6 mm wide, so it cannot touch the neighbouring HiTE box.
XA_COPY_FS = 4.8
XA_HATCH_LW = 0.4       # global rcParams value; this is the only place in the figure that uses hatch
