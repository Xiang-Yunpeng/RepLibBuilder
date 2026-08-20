#!/usr/bin/env python3
"""
Dimension A visualization — ONE combined multi-panel figure (HiTE-paper style).

One panel per species; within each panel, stacked bars of
Perfect / Good / Present / Not_found COUNTS for each test library vs the
species' gold standard. Each panel keeps its OWN y-axis because gold-library
sizes differ by ~10x (e.g. Drosophila ~300 vs Oryza ~3000 sequences).

Because every gold sequence is classified into exactly one of the four
categories, all bars in a panel reach the same total height (= n_gold). What
varies is the COMPOSITION (how much is Perfect vs Not_found) — i.e. library
quality.

INPUT : <WORK>/2_eval/1_evalA/redo_flynn/2_score/<species>/dimA_long.tsv
OUTPUT: <WORK>/2_eval/1_evalA/redo_flynn/figures/A_v1_countstack.{png,pdf}

This is the CORE (main) figure: 3 de novo tools (HiTE / EDTA / RM2) + RLB-full
(repair_cluster, shown as "RLB"). The 4-variant 2x2 ablation is drawn by the
companion plot_dimA_ablation.py; the per-species helper is plot_dimA.py.

Edit ONLY: ROOT, SPECIES, LIB_ORDER (and the style block if you want).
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

# Panel order, left -> right. Drop a species and it simply won't be drawn;
# a species with no dimA_long.tsv yet is skipped automatically (e.g. before
# its RM/scoring is done).
SPECIES   = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
             "Oryza_sativa", "Zea_mays"]

# Bar order within each panel, left -> right. CORE (main) figure = 3 de novo
# tools + RLB-full (repair_cluster), placed last so it reads as the "punchline"
# the way HiTE place themselves rightmost. The 4-variant ablation lives in the
# companion plot_dimA_ablation.py.
LIB_ORDER = ["HiTE", "EDTA", "RM2", "repair_cluster"]

# internal key -> x-axis display label (keys stay filesystem-safe = RM out dirs)
DISPLAY = {"repair_cluster": "RLB"}

# A paper figure must NOT silently drop an expected bar. If a species is drawn
# but is missing any LIB_ORDER library (e.g. its .out never got produced), abort
# loudly instead of rendering a short panel. Set False only for an intentional
# incomplete preview while RM/scoring is still running.
STRICT = True

# =========================================================================
# Style — RLB figure STYLE_SPEC 2026-07-18, principle 1 (quality gradient)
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
PANEL_W          = 3.0        # inches per panel; raised for the 4-bar core figure
PANEL_H          = 4.6
WSPACE           = 0.32       # gap between panels — smaller = tighter
PER_PANEL_YLABEL = False      # True -> "Families number" on every panel (full
                              # HiTE look); False -> leftmost panel only (tidier)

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
    "xtick.labelsize": 8,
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
    incomplete = []                       # (species, [missing libs]) among drawn panels
    for sp in SPECIES:
        long_tsv = f"{SCORE_ROOT}/{sp}/dimA_long.tsv"
        if not os.path.isfile(long_tsv):
            print(f"[skip] {sp}: no dimA_long.tsv yet")
            continue
        data = read_long(long_tsv)
        libs = [l for l in LIB_ORDER if l in data]
        if not libs:
            print(f"[skip] {sp}: no libraries in {long_tsv} match LIB_ORDER")
            continue
        missing = [l for l in LIB_ORDER if l not in data]
        if missing:
            print(f"[WARN] {sp}: MISSING {missing} -> panel would show only "
                  f"{len(libs)}/{len(LIB_ORDER)} bars ({[DISPLAY.get(l, l) for l in libs]})")
            incomplete.append((sp, missing))
        n_gold = sum(data[libs[0]][c][0] for c in CATEGORIES)
        panels.append((sp, libs, data, n_gold))
    if incomplete and STRICT:
        detail = "; ".join(f"{sp}: missing {[DISPLAY.get(l, l) for l in m]}"
                           for sp, m in incomplete)
        raise SystemExit(
            f"[ABORT] {len(incomplete)} species would render an INCOMPLETE panel "
            f"({detail}). Run RM + scoring for the missing libraries, or set "
            f"STRICT=False in this script to force a partial figure.")
    return panels


def main():
    os.makedirs(PLOT_ROOT, exist_ok=True)
    panels = collect()
    if not panels:
        raise SystemExit("No species with dimA_long.tsv found — run scoring first.")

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
                     bbox_to_anchor=(0.5, -0.05), columnspacing=1.6,
                     handlelength=1.2, handleheight=1.2)

    # Arabidopsis caveat footnote — small, light grey, below the legend so it
    # never overlaps bars, count labels, or the legend row.
    note = fig.text(0.5, -0.11, FOOTNOTE, ha="center", va="top",
                    fontsize=7.5, color="#8A8A8A")

    fig.subplots_adjust(wspace=WSPACE)
    stem = "A_v1_countstack"
    fig.savefig(f"{PLOT_ROOT}/{stem}.png", dpi=300,
                bbox_inches="tight", bbox_extra_artists=[leg, note])
    fig.savefig(f"{PLOT_ROOT}/{stem}.pdf",
                bbox_inches="tight", bbox_extra_artists=[leg, note])
    plt.close(fig)
    print(f"[ok] {PLOT_ROOT}/{stem}.png / .pdf  ({n} species)")


if __name__ == "__main__":
    main()
