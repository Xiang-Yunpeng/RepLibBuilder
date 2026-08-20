#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module C - combined class confusion: ALL species stacked, one ROW per species.

Reads the standard step-2 outputs  <classify_root>/<species>/<tier>/<tool>.confusion_class.tsv
and writes ONE figure laid out as a grid:
    rows    = species (top -> bottom)
    columns = tools
    each cell = gold-class (y) x test-class (x) heatmap, ROW-NORMALISED
                (i.e. "where does each gold class go?"), Blues, 0..1.

A single shared class axis (classes present anywhere, in canonical order) is used for
every cell so the panels are directly comparable. Class tick labels appear only on the
bottom row (x) and left column (y); tool names head the columns; species label each row.
One shared colorbar on the right. Counts are annotated in non-empty cells.

Runs off existing 2_classify outputs only (no blast / classify re-run). matplotlib only.
"""
import argparse, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CLASS_AXIS = ["LTR", "LINE", "SINE", "DNA", "RC", "PLE", "Retroposon", "Unknown"]
SP_LABEL = {
    "Arabidopsis_thaliana":    "A. thaliana",
    "Danio_rerio":             "D. rerio",
    "Drosophila_melanogaster": "D. melanogaster",
    "Oryza_sativa":            "O. sativa",
    "Zea_mays":                "Z. mays",
}

# The 4+4 pattern: TWO confusion grids from the SAME matrices, chosen by
# --variant_set (columns = the tool subset). Internal KEYS stay filesystem-safe
# (= 2_classify/<sp>/<tier>/<KEY>.confusion_class.tsv); DISPLAY only relabels the
# column headers -- it NEVER changes a path or the tool order.
#   core     = HiTE/EDTA/RM2 + RLB-full (repair_cluster shown "RLB")  -> main Fig
#   ablation = RLB 2x2 factorial full/rep/clu/raw                     -> supplement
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
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "pdf.fonttype": 42, "ps.fonttype": 42,
})

def read_confusion(path):
    if not os.path.exists(path):
        return None
    rows = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = {hdr[i]: int(v) for i, v in enumerate(f[1:])}
    return hdr, rows

def strict_guard(classify_root, tier, species, tools, fname_tmpl, display, strict):
    """A paper figure must NOT silently drop a cell. A drawn species must have
    EVERY requested tool's confusion matrix; otherwise its row would render an
    "n/a" cell. strict -> ABORT loudly; --no_strict -> WARN and keep going (the
    missing cell stays "n/a"). Keys stay filesystem-safe; `display` only makes
    the message readable."""
    incomplete = []
    for sp in species:
        missing = [t for t in tools
                   if not os.path.exists(os.path.join(
                       classify_root, sp, tier, fname_tmpl.format(t=t)))]
        if missing:
            incomplete.append((sp, missing))
            print(f"[WARN] {sp}: MISSING {[display.get(t, t) for t in missing]} "
                  f"-> row would show {len(tools) - len(missing)}/{len(tools)} cells")
    if incomplete and strict:
        detail = "; ".join(f"{sp}: missing {[display.get(t, t) for t in m]}"
                           for sp, m in incomplete)
        raise SystemExit(
            f"[ABORT] {len(incomplete)} species would render an INCOMPLETE grid "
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
    ap.add_argument("--no_annot", action="store_true", help="hide the per-cell count labels")
    ap.add_argument("--out_name", default=None,
                    help="default: evalC_confusion_all_species_<variant_set>")
    ap.add_argument("--no_strict", dest="strict", action="store_false",
                    help="allow a drawn species to miss a tool (n/a cell + WARN) "
                         "instead of aborting")
    ap.set_defaults(strict=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    vs = VARIANT_SETS[a.variant_set]
    tools = a.tools if a.tools else list(vs["tools"])
    display = vs["display"]
    out_name = a.out_name or f"evalC_confusion_all_species_{a.variant_set}"

    species = [sp for sp in a.species
               if os.path.isdir(os.path.join(a.classify_root, sp, a.tier))]
    if not species:
        raise SystemExit(f"No <species>/{a.tier}/ dirs under {a.classify_root}")
    # STRICT: a drawn species must have every requested tool's confusion matrix.
    strict_guard(a.classify_root, a.tier, species, tools,
                 "{t}.confusion_class.tsv", display, a.strict)

    # cache matrices and find the common (present) class axis across EVERYTHING
    mats = {}              # (sp, tool) -> (hdr, rows)
    present = set()
    for sp in species:
        for t in tools:
            r = read_confusion(os.path.join(a.classify_root, sp, a.tier, f"{t}.confusion_class.tsv"))
            if r is None:
                continue
            hdr, rows = r
            mats[(sp, t)] = (hdr, rows)
            for g in rows:
                for tc in hdr:
                    if rows[g].get(tc, 0) > 0:
                        present.add(g); present.add(tc)
    axis = [c for c in CLASS_AXIS if c in present] or CLASS_AXIS
    naxis = len(axis)
    fs = 6 if naxis <= 6 else 5

    nsp, ntool = len(species), len(tools)
    fig, axes = plt.subplots(nsp, ntool,
                             figsize=(1.95 * ntool + 1.8, 1.95 * nsp + 1.2),
                             squeeze=False, constrained_layout=True)

    im = None
    for ri, sp in enumerate(species):
        for ci, t in enumerate(tools):
            ax = axes[ri][ci]
            mt = mats.get((sp, t))
            if mt is None:
                ax.text(0.5, 0.5, "n/a", ha="center", va="center", color="#999", fontsize=9)
                ax.set_xticks([]); ax.set_yticks([])
            else:
                hdr, rows = mt
                M = np.array([[rows.get(g, {}).get(tc, 0) for tc in axis] for g in axis], float)
                rowsum = M.sum(1, keepdims=True)
                frac = np.divide(M, rowsum, out=np.zeros_like(M), where=rowsum > 0)
                im = ax.imshow(frac, cmap="Blues", vmin=0, vmax=1, aspect="auto")
                if not a.no_annot:
                    for i in range(naxis):
                        for j in range(naxis):
                            if M[i, j] > 0:
                                ax.text(j, i, int(M[i, j]), ha="center", va="center",
                                        fontsize=fs, color="white" if frac[i, j] > 0.55 else "#222")
                # ticks only on the outer edges of the grid
                if ri == nsp - 1:
                    ax.set_xticks(range(naxis)); ax.set_xticklabels(axis, rotation=45, ha="right", fontsize=7)
                else:
                    ax.set_xticks([])
                if ci == 0:
                    ax.set_yticks(range(naxis)); ax.set_yticklabels(axis, fontsize=7)
                else:
                    ax.set_yticks([])
            # column headers (tools) on the top row, species labels on the left column
            if ri == 0:
                ax.set_title(display.get(t, t), fontsize=11, pad=6)
            if ci == 0:
                ax.set_ylabel(SP_LABEL.get(sp, sp.replace("_", " ")),
                              fontsize=12, fontstyle="italic", fontfamily="serif",
                              labelpad=8, rotation=90)
            ax.tick_params(length=0)

    if im is not None:
        cb = fig.colorbar(im, ax=axes, shrink=0.55, pad=0.015, fraction=0.05)
        cb.set_label("row fraction  (gold class \u2192 test class)", fontsize=9)
        cb.ax.tick_params(labelsize=8)

    # Title + shared axis captions via fig.text (Figure.supxlabel/supylabel need
    # matplotlib >= 3.4). Placed just OUTSIDE the [0,1] axes box so they never
    # overlap the panels; savefig(bbox_inches="tight") expands to include them.
    fig.text(0.5, 1.015,
             f"Module C  \u00b7  class confusion (gold \u2192 test, row-normalized)  \u00b7  "
             f"{a.variant_set}  \u00b7  tier {a.tier}",
             ha="center", va="bottom", fontsize=12.5)
    fig.text(0.5, -0.005, "test class", ha="center", va="top", fontsize=10)
    fig.text(-0.005, 0.5, "gold class", ha="right", va="center", rotation="vertical", fontsize=10)

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"{out_name}.{ext}"),
                    bbox_inches="tight", dpi=300)
    plt.close(fig)
    print(f"variant_set: {a.variant_set}")
    print(f"species: {species}")
    print(f"tools  : {tools}  (display: {[display.get(t, t) for t in tools]})")
    print(f"class axis: {axis}")
    print(f"Wrote {os.path.join(a.out_dir, out_name)}.pdf (+ .png)")

if __name__ == "__main__":
    main()
