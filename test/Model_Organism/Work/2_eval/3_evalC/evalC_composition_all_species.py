#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module C - combined composition: ALL species in one row, HiTE-paper style.

Reads the standard step-2 outputs  <classify_root>/<species>/<tier>/<tool>.pairs.tsv
and writes ONE figure with one panel per species (e.g. 5-in-a-row), tools on the
x-axis, bars stacked by the six classification-outcome buckets.

Default  : each bar normalised to % of the judgeable matched set (the evalC_composition
           metric); the bucket value is printed inside each segment, n=<judgeable>
           above each bar.
--as_counts: bar height = family counts instead, counts printed inside segments
           (closest to the HiTE figure, which plots family counts).

Aesthetic borrowed from Hu et al. 2024 (HiTE): clean panels, italic species titles,
in-segment value labels, minimal spines. Bucket colours keep the existing semantic
gradient (dark green = perfect -> red = misclassified -> grey = unclassified), which
maps to quality better than an arbitrary 4-colour palette.

Runs off existing 2_classify outputs only (no blast / classify re-run). matplotlib only.
"""
import argparse, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

UNK = {"", "unknown", "unclassified", "unspecified", "na", "none"}
# bucket order bottom -> top (best -> worst) + colours (same as evalC_plot.py)
BUCKETS = [                                                              # v2 soft palette, with yellow
    ("L1_perfect",            "Perfect (class + superfamily)",            "#4E9E5B"),
    ("L2_near_perfect",       "Near-perfect (same superfamily lineage)",  "#8FC98D"),
    ("L3b_super_unattempted", "Class right, superfamily not given",       "#F2C14E"),
    ("L3a_super_mismatch",    "Class right, superfamily wrong",           "#E8743B"),
    ("L4_misclass",           "Misclassified (wrong class)",              "#C0453A"),
    ("L5a_unclassified",      "Unclassified (test = Unknown)",            "#C2C2C2"),
]
SP_LABEL = {  # pretty, italic-friendly species labels (genus abbreviated, HiTE-style)
    "Arabidopsis_thaliana":    "A. thaliana",
    "Danio_rerio":             "D. rerio",
    "Drosophila_melanogaster": "D. melanogaster",
    "Oryza_sativa":            "O. sativa",
    "Zea_mays":                "Z. mays",
}

# The 4+4 pattern: TWO figures from the SAME metric, chosen by --variant_set.
#   core     = 3 de novo tools + RLB-full (repair_cluster shown as "RLB")  -> main Fig
#   ablation = the RLB 2x2 factorial, hero first, short labels             -> supplement
#       repair_cluster full  (+TEsorter repair, +80-80-80 clustering) = RLB-full
#       repair_nocluster rep (+repair, -cluster)  repair-only
#       norepair_cluster clu (-repair, +cluster)  cluster-only
#       norepair_nocluster raw (-repair, -cluster) naive merge
# Internal KEYS stay filesystem-safe (= 2_classify/<sp>/<tier>/<KEY>.pairs.tsv);
# DISPLAY only relabels the x-axis ticks -- it NEVER changes a path or the order.
VARIANT_SETS = {
    "core": {
        "tools":   ["HiTE", "EDTA", "RM2", "repair_cluster"],
        "display": {"repair_cluster": "RLB"},
    },
    "ablation": {
        "tools":   ["repair_cluster", "repair_nocluster",
                    "norepair_cluster", "norepair_nocluster"],
        "display": {"repair_cluster": "full", "repair_nocluster": "rep",
                    "norepair_cluster": "clu", "norepair_nocluster": "raw"},
    },
}

plt.rcParams.update({
    "font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "pdf.fonttype": 42, "ps.fonttype": 42,
})

def is_unk(s):
    return s.strip().lower() in UNK

def read_pairs(path):
    """ dict bucket->count using the fine (L3 split) scheme, plus n_judge. """
    counts = {b[0]: 0 for b in BUCKETS}
    n_judge = 0
    if not os.path.exists(path):
        return counts, 0
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            b = f[idx["bucket"]]
            if b == "L5b_gold_unjudgeable":
                continue                       # excluded from the judgeable denominator
            if b == "L3_superfam":             # legacy coarse label (current classify already splits)
                ts, gs = f[idx["test_super"]], f[idx["gold_super"]]
                b = "L3b_super_unattempted" if (is_unk(ts) or is_unk(gs)) else "L3a_super_mismatch"
            if b in counts:
                counts[b] += 1
                n_judge += 1
    return counts, n_judge

def text_color(hexcol):
    r, g, b = (int(hexcol[i:i + 2], 16) for i in (1, 3, 5))
    return "white" if (0.299 * r + 0.587 * g + 0.114 * b) < 140 else "#222222"

def strict_guard(classify_root, tier, species, tools, fname_tmpl, display, strict):
    """A paper figure must NOT silently drop a bar. A drawn species must have
    EVERY requested tool's result file; otherwise its panel would render a
    short/empty bar. strict -> ABORT loudly; --no_strict -> WARN and keep going
    (the missing bar is left empty / n=0). Keys stay filesystem-safe; `display`
    is used only to make the message readable."""
    incomplete = []
    for sp in species:
        missing = [t for t in tools
                   if not os.path.exists(os.path.join(
                       classify_root, sp, tier, fname_tmpl.format(t=t)))]
        if missing:
            incomplete.append((sp, missing))
            print(f"[WARN] {sp}: MISSING {[display.get(t, t) for t in missing]} "
                  f"-> panel would show {len(tools) - len(missing)}/{len(tools)} bars")
    if incomplete and strict:
        detail = "; ".join(f"{sp}: missing {[display.get(t, t) for t in m]}"
                           for sp, m in incomplete)
        raise SystemExit(
            f"[ABORT] {len(incomplete)} species would render an INCOMPLETE panel "
            f"({detail}). Run blastn + classify for the missing tools, or pass "
            f"--no_strict to force a partial figure.")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classify_root", required=True, help="2_classify dir")
    ap.add_argument("--out_dir", required=True, help="3_plotting dir")
    ap.add_argument("--tier", default="80")
    ap.add_argument("--species", nargs="+",
                    default=["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
                             "Oryza_sativa", "Zea_mays"])
    ap.add_argument("--variant_set", choices=["core", "ablation"], default="core",
                    help="core = HiTE/EDTA/RM2/RLB (main Fig); "
                         "ablation = the 4 RLB 2x2 variants (full/rep/clu/raw)")
    ap.add_argument("--tools", nargs="+", default=None,
                    help="override the ordered tool KEYS (default: the --variant_set list)")
    ap.add_argument("--as_counts", action="store_true",
                    help="bar height = family counts (default: %% of judgeable)")
    ap.add_argument("--label_min", type=float, default=3.0,
                    help="hide in-segment labels for segments below this %% of the bar (default 3)")
    ap.add_argument("--out_name", default=None,
                    help="default: evalC_composition_all_species_<variant_set>")
    ap.add_argument("--no_strict", dest="strict", action="store_false",
                    help="allow a drawn species to miss a tool (empty bar + WARN) "
                         "instead of aborting")
    ap.set_defaults(strict=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    vs = VARIANT_SETS[a.variant_set]
    tools = a.tools if a.tools else list(vs["tools"])
    display = vs["display"]
    out_name = a.out_name or f"evalC_composition_all_species_{a.variant_set}"

    species = [sp for sp in a.species
               if os.path.isdir(os.path.join(a.classify_root, sp, a.tier))]
    if not species:
        raise SystemExit(f"No <species>/{a.tier}/ dirs under {a.classify_root}")
    # STRICT: a drawn species must have every requested tool's pairs.tsv.
    strict_guard(a.classify_root, a.tier, species, tools,
                 "{t}.pairs.tsv", display, a.strict)

    nsp = len(species)
    # as_counts: each species panel keeps its OWN y-axis scale (family counts differ
    # a lot between species) -> sharey=False. %-mode bars all top out ~100 -> sharey=True.
    fig, axes = plt.subplots(1, nsp, figsize=(2.7 * nsp, 5.4), sharey=not a.as_counts)
    if nsp == 1:
        axes = [axes]
    x = np.arange(len(tools))

    for ax, sp in zip(axes, species):
        vals = {b[0]: [] for b in BUCKETS}
        totals = []
        for t in tools:
            c, nj = read_pairs(os.path.join(a.classify_root, sp, a.tier, f"{t}.pairs.tsv"))
            totals.append(nj)
            for b, _, _ in BUCKETS:
                vals[b].append(c[b] if a.as_counts else (100.0 * c[b] / nj if nj else 0.0))
        bottom = np.zeros(len(tools))
        for b, lab, col in BUCKETS:
            v = np.array(vals[b], float)
            ax.bar(x, v, bottom=bottom, color=col, width=0.66,
                   label=lab, edgecolor="none")
            tc = text_color(col)
            for xi, vi, bi, tot in zip(x, v, bottom, totals):
                if vi <= 0:
                    continue
                if a.as_counts:
                    frac_of_bar = (100.0 * vi / tot) if tot else 0.0
                    txt = f"{int(round(vi))}"
                else:
                    frac_of_bar = vi          # bar is ~100, so the % IS its share of the bar
                    txt = f"{vi:.0f}"
                if frac_of_bar >= a.label_min:
                    ax.text(xi, bi + vi / 2.0, txt, ha="center", va="center",
                            fontsize=8, color=tc)
            bottom += v
        if not a.as_counts:
            for xi, tot in zip(x, totals):
                ax.text(xi, 101.5, f"n={tot}", ha="center", va="bottom",
                        fontsize=7.5, color="#444")
            ax.set_ylim(0, 112)
        else:
            ax_ymax = bottom.max() if len(bottom) else 0.0        # own scale per species
            ax.set_ylim(0, ax_ymax * 1.12 if ax_ymax else 1.0)
        ax.set_xticks(x)
        ax.set_xticklabels([display.get(t, t) for t in tools], fontsize=10)
        ax.set_title(SP_LABEL.get(sp, sp.replace("_", " ")),
                     fontsize=13, fontstyle="italic", fontfamily="serif", pad=10)
        ax.tick_params(length=0)
        ax.spines["bottom"].set_zorder(10)   # black baseline above bars
        ax.margins(x=0.06)

    axes[0].set_ylabel("Families (judgeable matched)" if a.as_counts
                       else "% of judgeable matched families")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles[::-1], labels[::-1], loc="lower center", ncol=3,
               frameon=False, fontsize=9.5, bbox_to_anchor=(0.5, -0.02))
    metric = "family counts" if a.as_counts else "% of judgeable"
    fig.suptitle(f"Module C  \u00b7  classification outcome composition  \u00b7  {a.variant_set}  \u00b7  "
                 f"tier {a.tier}  ({metric})", fontsize=13, y=1.0)
    fig.tight_layout(rect=[0, 0.08, 1, 0.96])
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"{out_name}.{ext}"),
                    bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"variant_set: {a.variant_set}")
    print(f"species: {species}")
    print(f"tools  : {tools}  (display: {[display.get(t, t) for t in tools]})")
    print(f"Wrote {os.path.join(a.out_dir, out_name)}.pdf (+ .png)")

if __name__ == "__main__":
    main()
