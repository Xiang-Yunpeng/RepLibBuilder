#!/usr/bin/env python3
"""
Dimension A visualization — RLB 2x2 ABLATION, one combined multi-panel figure.

Companion to plot_dimA_combined.py (the CORE figure). Same metric, same stacked
Perfect / Good / Present / Not_found COUNTS, but the bars are the four RLB
variants instead of the de novo tools, so it isolates the value of each RLB
step:

    repair_cluster      full  RLB-full     (+TEsorter repair, +80-80-80 clustering)
    repair_nocluster    rep   repair-only  (+TEsorter repair, -clustering)
    norepair_cluster    clu   cluster-only (-repair,          +clustering)
    norepair_nocluster  raw   neither      (-repair,          -clustering) = naive merge
  (x-axis labels are the short forms full/rep/clu/raw; the RM output dir keeps the long name)

full vs repair-only  -> value of stratified clustering
full vs cluster-only -> value of TEsorter repair
neither              -> naive baseline

One panel per species, each with its OWN y-axis (gold-library sizes differ ~10x).
Every gold sequence lands in exactly one category, so all bars reach n_gold; only
the COMPOSITION varies.

INPUT : <WORK>/2_eval/1_evalA/redo_flynn/2_score/<species>/dimA_long.tsv
OUTPUT: <WORK>/2_eval/1_evalA/redo_flynn/figures/A_v1_ablation.{png,pdf}

Edit ONLY: ROOT, SPECIES, LIB_ORDER, DISPLAY (and the style block if you want).
"""
import os
import csv
from collections import defaultdict
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.ticker import MaxNLocator

# =========================================================================
# CONFIG
# =========================================================================
ROOT       = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work"
EVALA      = f"{ROOT}/2_eval/1_evalA"
SCORE_ROOT = f"{EVALA}/redo_flynn/2_score"
PLOT_ROOT  = f"{EVALA}/redo_flynn/figures"

# Panel order, left -> right. A species with no dimA_long.tsv yet is skipped.
SPECIES   = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
             "Oryza_sativa", "Zea_mays"]

# Bar order within each panel, left -> right = the 2x2 factorial, hero first.
LIB_ORDER = ["repair_cluster", "repair_nocluster",
             "norepair_cluster", "norepair_nocluster"]

# internal key (= RM out dir) -> short x-axis label. Decode for the caption:
#   full = +repair +cluster (RLB-full) ; rep = repair-only (+repair -cluster) ;
#   clu = cluster-only (-repair +cluster) ; raw = neither / naive merge.
DISPLAY = {
    "repair_cluster":     "full",   # RLB-full    : +TEsorter repair, +clustering
    "repair_nocluster":   "rep",    # repair-only : +repair, -clustering
    "norepair_cluster":   "clu",    # cluster-only: -repair, +clustering
    "norepair_nocluster": "raw",    # neither      : -repair, -clustering (naive merge)
}

# A paper figure must NOT silently drop a variant bar. If a species is drawn but
# is missing any of the 4 variants (e.g. its .out never got produced), abort
# loudly instead of rendering a short panel. Set False only for an intentional
# incomplete preview while RM/scoring is still running.
STRICT = True

# =========================================================================
# Style — same palette as the core figure (RLB STYLE_SPEC 2026-07-18, principle 1)
# best -> worst = green (recovered) > red (present-but-misclassified) > gray.
# =========================================================================
CATEGORIES = ["Perfect", "Good", "Present", "Not_found"]   # bottom -> top
COLORS = {                    # v2 soft palette with yellow (STYLE_SPEC unified quality palette v2)
    "Perfect":   "#4E9E5B",   # soft green  (best)
    "Good":      "#F2C14E",   # yellow
    "Present":   "#E8743B",   # coral orange (signal present but misclassified)
    "Not_found": "#C2C2C2",   # soft gray   (worst / missing)
}
TXT_COLOR = {                 # on-bar count colour, chosen for contrast
    "Perfect":   "white",     # green  -> white
    "Good":      "#333333",   # yellow -> dark
    "Present":   "#333333",   # orange -> dark
    "Not_found": "#333333",   # gray   -> dark
}

LABEL_MIN_FRAC   = 0.02       # skip count labels for slivers (<2% of n_gold)
BAR_WIDTH        = 0.62
PANEL_W          = 3.0        # inches per panel; 4 short single-word labels
PANEL_H          = 4.8
WSPACE           = 0.34       # gap between panels — smaller = tighter
PER_PANEL_YLABEL = False      # True -> "Families number" on every panel;
                              # False -> leftmost panel only (tidier)

# Arabidopsis caveat: its TAIR10 gold is a per-copy annotation (not consensus
# families), so every library scores very high Not_found — an axis artefact, not
# a quality signal. Flag the panel with "*" and explain in a bottom footnote.
STAR_SPECIES = "Arabidopsis_thaliana"
FOOTNOTE = ("*Arabidopsis gold = TAIR10 per-copy TE annotation (31,189 entries), "
            "not consensus families; all libraries therefore show very high "
            "Not_found. Compare libraries within, not across, species.")

mpl.rcParams.update({
    "font.family": "DejaVu Sans",
    "pdf.fonttype": 42,       # editable text in PDF (TrueType, not Type3)
    "ps.fonttype":  42,
    "axes.spines.top":   False,
    "axes.spines.right": False,
    "axes.labelsize": 10,
    "axes.titlesize": 11,
    "xtick.labelsize": 8,     # short single-word variant labels
    "ytick.labelsize": 8,
    "legend.fontsize": 8.5,
    "legend.frameon": False,
})


def read_long(path):
    """dict[lib][category] = (count, pct)."""
    d = defaultdict(dict)
    with open(path) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            d[row["library"]][row["category"]] = (
                int(row["count"]), float(row["percent"]))
    return d


def collect():
    """Ordered list of (species, libs_present, data, n_gold) with data."""
    panels = []
    incomplete = []                       # (species, [missing variants]) among drawn panels
    for sp in SPECIES:
        long_tsv = f"{SCORE_ROOT}/{sp}/dimA_long.tsv"
        if not os.path.isfile(long_tsv):
            print(f"[skip] {sp}: no dimA_long.tsv yet")
            continue
        data = read_long(long_tsv)
        libs = [l for l in LIB_ORDER if l in data]
        if not libs:
            print(f"[skip] {sp}: no RLB variants in {long_tsv} match LIB_ORDER")
            continue
        missing = [l for l in LIB_ORDER if l not in data]
        if missing:
            print(f"[WARN] {sp}: MISSING variants {missing} -> panel would show "
                  f"only {len(libs)}/{len(LIB_ORDER)} bars")
            incomplete.append((sp, missing))
        n_gold = sum(data[libs[0]][c][0] for c in CATEGORIES)
        panels.append((sp, libs, data, n_gold))
    if incomplete and STRICT:
        detail = "; ".join(f"{sp}: missing {m}" for sp, m in incomplete)
        raise SystemExit(
            f"[ABORT] {len(incomplete)} species would render an INCOMPLETE ablation "
            f"panel ({detail}). Run RM + scoring for the missing variants, or set "
            f"STRICT=False in this script to force a partial figure.")
    return panels


def main():
    os.makedirs(PLOT_ROOT, exist_ok=True)
    panels = collect()
    if not panels:
        raise SystemExit("No species with RLB-variant dimA_long.tsv found — "
                         "run RM + scoring for the variants first.")

    n = len(panels)
    fig, axes = plt.subplots(1, n, figsize=(PANEL_W * n + 1.2, PANEL_H),
                             sharey=False, squeeze=False)   # each panel own y-axis
    axes = axes[0]

    for ax, (sp, libs, data, n_gold) in zip(axes, panels):
        x = list(range(len(libs)))
        bottoms = [0.0] * len(libs)
        for cat in CATEGORIES:
            heights = [data[l][cat][0] for l in libs]          # COUNTS
            ax.bar(x, heights, bottom=bottoms, width=BAR_WIDTH,
                   color=COLORS[cat], edgecolor="none",
                   label=cat)
            for i, (h, b) in enumerate(zip(heights, bottoms)):
                if n_gold == 0 or h / n_gold < LABEL_MIN_FRAC:
                    continue
                ax.text(i, b + h / 2, f"{h:,}", ha="center", va="center",
                        fontsize=8, color=TXT_COLOR[cat])
            bottoms = [b + h for b, h in zip(bottoms, heights)]

        ax.set_xticks(x)
        ax.set_xticklabels([DISPLAY.get(l, l) for l in libs])
        ax.set_ylim(0, n_gold * 1.06)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
        title = sp.replace("_", " ") + ("*" if sp == STAR_SPECIES else "")
        ax.set_title(title, style="italic", pad=8)   # trailing * -> footnote cue
        ax.tick_params(axis="x", length=0)
        ax.spines["bottom"].set_zorder(10)   # black baseline above bars
        ax.margins(x=0.08)
        if PER_PANEL_YLABEL:
            ax.set_ylabel("Families number")

    if not PER_PANEL_YLABEL:
        axes[0].set_ylabel("Families number")

    # single shared legend, natural order (Perfect ... Not_found), bottom-centre
    handles = [plt.Rectangle((0, 0), 1, 1, color=COLORS[c]) for c in CATEGORIES]
    leg = fig.legend(handles, CATEGORIES, loc="lower center", ncol=4,
                     bbox_to_anchor=(0.5, -0.06), columnspacing=1.6,
                     handlelength=1.2, handleheight=1.2)

    # Arabidopsis caveat footnote — small, light grey, below the legend so it
    # never overlaps bars, count labels, or the legend row.
    note = fig.text(0.5, -0.12, FOOTNOTE, ha="center", va="top",
                    fontsize=7.5, color="#8A8A8A")

    fig.subplots_adjust(wspace=WSPACE)
    stem = "A_v1_ablation"
    fig.savefig(f"{PLOT_ROOT}/{stem}.png", dpi=300,
                bbox_inches="tight", bbox_extra_artists=[leg, note])
    fig.savefig(f"{PLOT_ROOT}/{stem}.pdf",
                bbox_inches="tight", bbox_extra_artists=[leg, note])
    plt.close(fig)
    print(f"[ok] {PLOT_ROOT}/{stem}.png / .pdf  ({n} species)")


if __name__ == "__main__":
    main()
