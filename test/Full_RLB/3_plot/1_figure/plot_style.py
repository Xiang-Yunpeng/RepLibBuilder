#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Unified style for the RLB manuscript figures. Inherits the palette from draw_sankey.py and figure_restyle/STYLE_SPEC.md v2.

★ Keep the palette exactly as inherited from the parent script -- change it and the new
  figures no longer match the already-finalised Sankey diagram.
★ Known issue inherited from the parent: SRC_COLOR["Repbase"] and CLS_COLOR["DNA"] are
  both #4C78A8. Here the two never collide because "source" and "class" appear in
  separate regions of the figure and each carries its own legend, so the colours were
  left unchanged.
"""
import matplotlib

matplotlib.use("Agg")

matplotlib.rcParams.update({
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    # Liberation Sans must be named explicitly; naming Arial silently falls back to DejaVu Sans
    "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
    # Italic species names go through mathtext; without "custom" the DejaVu math font gets
    # pulled in and DejaVu ends up mixed into the PDF
    "mathtext.fontset": "custom",
    "mathtext.rm": "Liberation Sans",
    "mathtext.it": "Liberation Sans:italic",
    "mathtext.bf": "Liberation Sans:bold",
    # Under a custom fontset, leaving these three unset sends matplotlib looking for
    # cursive/monospace and silently pulls in DejaVu
    "mathtext.cal": "Liberation Sans:italic",
    "mathtext.sf": "Liberation Sans",
    "mathtext.tt": "Liberation Mono",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": False,
    "axes.linewidth": 0.7,
    "axes.labelsize": 8,
    "axes.titlesize": 8.5,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 6.8,
    "legend.frameon": False,
    "xtick.major.width": 0.7,
    "ytick.major.width": 0.7,
})

# The five data sources (SRC_COLOR from the parent script draw_sankey.py)
SRC_ORDER = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]
SRC_COLOR = {
    "Repbase": "#4C78A8",
    "Dfam": "#59A14F",
    "HiTE": "#EDC948",
    "EDTA": "#E15759",
    "RM2": "#76B7B2",
}

# ★ For zebrafish the gold standard IS the Repbase zebrafish library itself, so on the
#   zebrafish side the public libraries are not an independent yardstick:
#   all 18 Repbase entries hit themselves (100% is an identity), and 10 of the 15 Dfam
#   entries are all but identical to the gold standard.
#   Hence the SINE case study plots only the three de novo tools as bars, and draws no
#   reference line for the public libraries.
DENOVO_ORDER = ["HiTE", "EDTA", "RM2"]

# TE class (CLS_COLOR from the parent script draw_sankey.py)
# All seven current panels are coloured by "source", so nobody uses this class palette;
# it is kept as a verbatim record of the parent palette. Should panel C ever be recoloured
# by class, take the values from here rather than digging through the Sankey script again.
CLS_COLOR = {
    "DNA": "#4C78A8",
    "LTR": "#E8743B",
    "SINE": "#5BA053",
    "LINE": "#B279A2",
    "RC": "#EEB33B",
    "PLE": "#7EB7C9",
    "Retroposon": "#D66A8E",
    "Unknown": "#B9BDBD",
    "Other": "#D5D5D5",
}
CLS_FALLBACK = "#9E9E9E"

# Diagnostic tags -- ★ hues and order follow RLB's own generated HTML report
# (the ECharts colour array at modules/rating_module/html_reporter.py:277, ordered by the
#  tags at :261, i.e. Tailwind emerald / blue / violet / amber / slate).
# ★ The colour values were switched to this figure's unified muted palette: the original
#   Tailwind values are one notch more saturated than the other Tableau-style muted colours
#   here and would jump off the page next to them. Do not revert to the Tailwind values;
#   do not change the hues or the order either.
# Suspected_FP from the old six-tag version was removed along with the de-FP refactor.
TAG_ORDER = ["Confirmed", "Corrected", "Recovered", "Exempted", "Unverified"]
TAG_COLOR = {
    "Confirmed": "#59A14F",     # muted green, = SRC_COLOR["Dfam"]
    "Corrected": "#4C78A8",     # muted blue,  = SRC_COLOR["Repbase"]
    "Recovered": "#B279A2",     # muted purple, = CLS_COLOR["LINE"]
    "Exempted": "#E8A33D",      # muted amber
    "Unverified": "#C7CBCE",    # muted grey
}

# The six triage buckets (quality gradient, best -> worst)
# ★ 2026-08-17 expanded from five buckets to six: once the gold-coverage column was added
#   on the SINE side, E_truncated appeared
#   (such a sequence really is a SINE, but covers less than half of the true SINE = too short).
#   The order, and the colour values and short keys of the other five buckets, are untouched;
#   the new bucket was merely inserted after A.
BUCKET_ORDER = ["A_true_SINE", "E_truncated", "B2_overextended", "B1_chimeric",
                "C_mislabeled", "D_unresolved"]
BUCKET_COLOR = {
    "A_true_SINE": "#4E9E5B",
    # ★ 2026-08-18 changed from the pale blue #7EB7C9 to the muted purple #B279A2
    #   (= CLS_COLOR["LINE"] of the parent). The pale blue differs from SRC_COLOR["RM2"]
    #   #76B7B2 by only 23 in the blue channel (CIEDE2000 = 10.1), and in the LINE companion
    #   figure panels (A) and (D) are coloured by source -- with RM2 being exactly that teal --
    #   while panel (B) is coloured by bucket: one colour with two meanings in a single figure.
    #   The muted purple is a value the first draft of the companion figure already used and
    #   that the project has validated; its minimum CIEDE2000 against the other five bucket
    #   colours and the five source colours is 22.1 (against the EDTA red; see
    #   check_bucket_colors.py). Run that script before changing this colour.
    "E_truncated": "#B279A2",
    "B2_overextended": "#F2C14E",
    "B1_chimeric": "#E8743B",
    "C_mislabeled": "#C0453A",
    "D_unresolved": "#C2C2C2",
}
# The legend carries only the short keys; the full definitions of the six buckets go in
# the figure caption
BUCKET_LABEL = {
    "A_true_SINE": "true SINE",
    "E_truncated": "truncated",
    "B2_overextended": "fragment only",
    "B1_chimeric": "fragment in TE",
    "C_mislabeled": "no SINE",
    "D_unresolved": "no match",
}

# The three de novo tools are distinguished by marker shape in panel (E), not by colour
# (colour is reserved for the six buckets)
DENOVO_MARKER = {"HiTE": "o", "EDTA": "s", "RM2": "^"}

# Cross-species SINE accuracy (panel G)
# Only the three species that have gold-standard SINE entries and pass the guard are plotted;
# maize and fruit fly have 0 gold-standard SINEs and cannot be evaluated.
XS_SPECIES = ["Arabidopsis", "Rice", "Zebrafish"]
XS_LATIN = {                       # rendered as mathtext italic; see the mathtext.* settings above
    "Arabidopsis": r"$\it{A.\ thaliana}$",
    "Rice": r"$\it{O.\ sativa}$",
    "Zebrafish": r"$\it{D.\ rerio}$",
}
XS_SRC = ["Dfam", "HiTE", "EDTA", "RM2"]
# Zebrafish Dfam is contaminated by self-hits against the gold standard (10 of its 15 entries
# are all but identical to the gold standard), so it is not plotted.
XS_SKIP = {("Zebrafish", "Dfam")}
# ★ The former XS_SMALL_N / XS_PALE (pale bars at alpha=0.42 when n < 20) has been dropped:
#   bars are now uniformly opaque. That small-sample information is instead carried by the
#   n printed on top of each bar (Arabidopsis Dfam n=6 / HiTE n=7, rice Dfam n=16), with the
#   caption stating that "the three cells with n < 20 are indicative only".

GREY_TXT = "#444444"
PANEL_FS = 9.0          # panel letter

# Separator for the per-bucket counts printed at the right of each row. ★ A single space
# runs the numbers together: in main-figure panel (E) the EDTA row "21 11" reads as "2111".
# A middle dot (U+00B7, present in Liberation Sans) is used rather than a widened space:
# the dot takes less room in the narrow margin, and pdftotext still extracts a string that
# can be split. Both figures must use the same value.
CELL_SEP = "·"


def fmt_med(v):
    """Median formatting: integers printed as-is, half-integers kept to one decimal place.

    ★ Do not revert to "%d" % int(v): that would print 3322.5 as 3322 and 4106.5 as 4106,
      which no longer matches the text (the text quotes the true values 3322.5 / 4106.5).
    """
    return "%d" % v if float(v).is_integer() else "%.1f" % v


def panel_letter(ax, letter, dx=-0.085, dy=1.06):
    ax.text(dx, dy, letter, transform=ax.transAxes,
            fontsize=PANEL_FS, fontweight="bold", va="top", ha="left")


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append(dict(zip(head, f)))
    return rows
