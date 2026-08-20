#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module C - cross-species roll-up (optional Step 4).

Reads each species' per-tier roll-up written by evalC_classify.py:
    <classify_root>/<species>/<tier>/summary_all_tools.tsv
and writes, in <out_dir>:
  evalC_cross_species_tier<tier>.tsv         long table: species x tool x headline metrics
  evalC_cross_species_tier<tier>.{pdf,png}
      top   : misclassification rate (L4 / judgeable, %) per tool, grouped by species,
              with the EDTA-paper reference lines (manual-curated <=2.4%, EDTA final <=7%)
      bottom: composite score (L1+L2+0.5*(L3a+L3b)) / judgeable, per tool, grouped by species

Tools / species that produced no rows simply leave a gap. matplotlib only; tools are
taken in the requested order so adding RLB later needs no edits.
"""
import argparse, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# internal KEY -> colour + legend DISPLAY name. Keys stay filesystem-safe (= the
# tool KEY written by evalC_classify.py); DISPLAY only relabels the legend.
COLORS = {"HiTE": "#dd8452", "EDTA": "#4c72b0", "RM2": "#55a868",
          "repair_cluster": "#c44e52", "repair_nocluster": "#8172b3",
          "norepair_cluster": "#937860", "norepair_nocluster": "#da8bc3"}
DISPLAY = {"repair_cluster": "RLB", "repair_nocluster": "RLB-rep",
           "norepair_cluster": "RLB-clu", "norepair_nocluster": "RLB-raw"}
DEFAULT_COLOR = "#777777"

plt.rcParams.update({
    "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 120, "pdf.fonttype": 42, "ps.fonttype": 42,
})

def read_rollup(path):
    """ list of dicts (one per tool row) from a summary_all_tools.tsv """
    rows = []
    if not os.path.exists(path):
        return rows
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(hdr):
                continue
            rows.append(dict(zip(hdr, f)))
    return rows

def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return float("nan")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--classify_root", required=True, help="2_classify dir (holds <species>/<tier>/...)")
    ap.add_argument("--out_dir", required=True, help="3_plotting dir")
    ap.add_argument("--tier", default="80")
    ap.add_argument("--species", nargs="+", required=True)
    ap.add_argument("--tools", nargs="+",
                    default=["HiTE", "EDTA", "RM2", "repair_cluster",
                             "repair_nocluster", "norepair_cluster", "norepair_nocluster"])
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    data = {}  # (species, tool) -> metric dict
    for sp in a.species:
        path = os.path.join(a.classify_root, sp, a.tier, "summary_all_tools.tsv")
        for r in read_rollup(path):
            data[(sp, r.get("tool", ""))] = r

    species = [s for s in a.species if any((s, t) in data for t in a.tools)]
    tools = [t for t in a.tools if any((s, t) in data for s in species)]
    if not species or not tools:
        raise SystemExit(f"No summary_all_tools.tsv rows under {a.classify_root}/<sp>/{a.tier}/")

    # ---- combined long table ----
    cols = ["species", "tool", "tier", "matched", "judge",
            "class_acc", "misclass", "unclass", "sf_conc", "score", "novel"]
    tsv = os.path.join(a.out_dir, f"evalC_cross_species_tier{a.tier}.tsv")
    with open(tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for sp in species:
            for t in tools:
                r = data.get((sp, t))
                if not r:
                    continue
                row = {"species": sp, **r}   # rollup rows carry no species field; inject the loop var
                fh.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")

    # ---- grouped-bar figure ----
    x = np.arange(len(species))
    gw = 0.8
    bw = gw / max(len(tools), 1)
    fig, (axm, axs) = plt.subplots(2, 1, figsize=(max(7.0, 1.6 * len(species) + 2.0), 8.0),
                                   sharex=True)
    for i, t in enumerate(tools):
        mis = np.array([fnum(data.get((sp, t), {}).get("misclass")) for sp in species])
        sco = np.array([fnum(data.get((sp, t), {}).get("score")) for sp in species])
        off = x - gw / 2 + (i + 0.5) * bw
        col = COLORS.get(t, DEFAULT_COLOR)
        lab = DISPLAY.get(t, t)
        axm.bar(off, mis, bw, label=lab, color=col, edgecolor="white", linewidth=0.5)
        axs.bar(off, sco, bw, label=lab, color=col, edgecolor="white", linewidth=0.5)

    # misclassification reference lines (EDTA, Ou et al. 2019)
    axm.axhspan(0, 2.4, color="#1a7d3a", alpha=0.07, zorder=0)
    axm.axhline(2.4, ls="--", lw=1, color="#1a7d3a")
    axm.axhline(7.0, ls="--", lw=1, color="#c0392b")
    axm.text(len(species) - 0.5, 2.4, " manual-curated \u22642.4%", va="bottom", ha="right",
             fontsize=8, color="#1a7d3a")
    axm.text(len(species) - 0.5, 7.0, " EDTA final \u22647%", va="bottom", ha="right",
             fontsize=8, color="#c0392b")
    axm.set_ylabel("misclassification rate\n(L4 / judgeable, %)")
    axm.set_title(f"Module C  \u00b7  cross-species classification  \u00b7  tier {a.tier}", fontsize=12)
    axm.set_ylim(bottom=0)

    axs.set_ylabel("composite score\n(L1+L2+0.5\u00b7(L3a+L3b)) / judgeable")
    axs.set_ylim(0, 1.0)
    axs.set_xticks(x)
    axs.set_xticklabels([s.replace("_", " ") for s in species], rotation=20, ha="right")

    handles, labels = axm.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=min(len(tools), 5),
               frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=[0, 0.05, 1, 0.97])
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(a.out_dir, f"evalC_cross_species_tier{a.tier}.{ext}"),
                    bbox_inches="tight", dpi=300)
    plt.close(fig)

    print(f"Wrote {tsv}")
    print(f"Wrote {os.path.join(a.out_dir, f'evalC_cross_species_tier{a.tier}.pdf')} (+ .png)")
    print(f"species: {species}")
    print(f"tools  : {tools}")

if __name__ == "__main__":
    main()
