#!/usr/bin/env python3
"""
Dimension D visualization -- RLB 2x2 ABLATION (supplement). RepLibBuilder.

Companion to plot_dimD_combined.py (the CORE figure). Same METRIC x SPECIES
matrix, same metrics, but the bars are the four RLB variants instead of the de
novo tools, so it isolates the value of each RLB step:

    repair_cluster      full  RLB-full     (+TEsorter repair, +80-80-80 clustering)
    repair_nocluster    rep   repair-only  (+TEsorter repair, -clustering)
    norepair_cluster    clu   cluster-only (-repair,          +clustering)
    norepair_nocluster  raw   neither      (-repair,          -clustering) = naive merge
  (x-axis labels are the short forms full/rep/clu/raw; the RM output dir / lib
   KEY keeps the long name -- a label change never changes a path.)

full vs repair-only  -> value of stratified clustering
full vs cluster-only -> value of TEsorter repair
neither              -> naive baseline

LAYOUT (step-major; the multi-species tree). For each species it reads, under
the shared evaluation directory <evald> (= the 4_evalD dir):
  1_inform/<species>.inform.tsv        (rows keyed by filesystem-safe lib KEY)
  2_redun/<species>/redun_summary.tsv

STRICT guard (default True): a paper figure must NOT silently drop a variant bar.
If a drawn species is missing an expected variant's RESULT (no inform row, or no
c0.80/cov0.80 redundancy entry) the script ABORTS loudly instead of rendering a
short panel. NOTE: none of the 4 variants have a genome-coverage row yet (see
dimD_inform.py COVERAGE CAVEAT), so their Genome_cov / Cov_efficiency cells are
"NA" -- these are rendered as an explicit "NA", NOT treated as missing and NOT a
cause to abort. Set STRICT=False only for an intentional incomplete preview.

Usage (driven by run_dimD.sh):
  python plot_dimD_ablation.py --evald /path/Work/2_eval/4_evalD \
                      -s "A. thaliana=Arabidopsis_thaliana" \
                      -s "D. rerio=Danio_rerio" \
                      -s "D. melanogaster=Drosophila_melanogaster" \
                      -s "O. sativa=Oryza_sativa" \
                      -s "Z. mays=Zea_mays" \
                      --out /path/Work/2_eval/4_evalD/3_plotting/FigS_dimD_ablation_all_species
"""

import argparse
import csv
import os

import matplotlib
matplotlib.use("Agg")
# editable text in the PDF/PS (TrueType, not outlines) -- style spec
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# The 2x2 factorial, hero first. Keys stay filesystem-safe (= RM out dirs).
LIB_ORDER = ["repair_cluster", "repair_nocluster",
             "norepair_cluster", "norepair_nocluster"]

# internal key -> short x-axis label. Decode for the caption:
#   full = +repair +cluster (RLB-full) ; rep = repair-only (+repair -cluster) ;
#   clu = cluster-only (-repair +cluster) ; raw = neither / naive merge.
# A label change must NEVER change a path or the enumeration.
DISPLAY = {
    "repair_cluster":     "full",   # RLB-full    : +TEsorter repair, +clustering
    "repair_nocluster":   "rep",    # repair-only : +repair, -clustering
    "norepair_cluster":   "clu",    # cluster-only: -repair, +clustering
    "norepair_nocluster": "raw",    # neither      : -repair, -clustering (naive)
}

PALETTE = {
    "repair_cluster":     "#C44E52",   # full : red hero
    "repair_nocluster":   "#4C72B0",   # rep  : blue
    "norepair_cluster":   "#55A868",   # clu  : green
    "norepair_nocluster": "#937860",   # raw  : brown
}
HERO_KEY  = "repair_cluster"
HERO_EDGE = "#014F7A"   # darker-blue thicker outline for the hero (no black frame)

# See module docstring. Default True; flip to False only for a deliberate preview.
STRICT = True

# (metric_id, row label, value formatter). 'redun80' from the redun file; the
# rest from the inform file.
METRICS = [
    ("Seq_count",      "Sequences (n)",        "{:.0f}"),
    ("Total_Mb",       "Library size (Mb)",    "{:.2f}"),
    ("Unknown_pct",    "Unknown (%)",          "{:.1f}"),
    ("Genome_cov_pct", "Genome coverage (%)",  "{:.1f}"),
    ("Cov_efficiency", "Cov. efficiency",      "{:.1f}"),
    ("redun80",        "Redundancy (%)",       "{:.1f}"),
]

# Metrics that legitimately come back "NA" for a present variant (no coverage
# row yet). Rendered as an explicit "NA", never a silent gap, never an abort.
NA_OK_METRICS = {"Genome_cov_pct", "Cov_efficiency"}

INFORM_KEYS = ("Seq_count", "Total_Mb", "Unknown_pct",
               "Genome_cov_pct", "Cov_efficiency")


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _num(raw):
    """Parse a numeric cell; 'NA'/'' -> nan (not a crash)."""
    if raw is None or raw.strip() in ("NA", ""):
        return float("nan")
    return float(raw)


def load_species(evald, species):
    """Return (data, missing) or None if the species has no inform.tsv yet.

    data    : dict[libkey][metric_id] -> float (nan for NA / absent)
    missing : list of variant keys absent as a *result* (no inform row OR no
              redun80). A present variant with an NA coverage cell is NOT missing.
    """
    inform_path = os.path.join(evald, "1_inform", species + ".inform.tsv")
    if not os.path.isfile(inform_path):
        return None
    redun_path = os.path.join(evald, "2_redun", species, "redun_summary.tsv")

    inform = {r["Library"]: r for r in read_tsv(inform_path)}
    redun80 = {}
    if os.path.exists(redun_path):
        for r in read_tsv(redun_path):
            if r["c_identity"] == "0.80" and r["coverage_aS_aL"] == "0.80":
                redun80[r["Library"]] = float(r["Redundancy_pct"])

    data, missing = {}, []
    for lib in LIB_ORDER:
        has_inform = lib in inform
        has_redun = lib in redun80
        if not has_inform or not has_redun:
            missing.append(lib)
        d = {}
        for k in INFORM_KEYS:
            d[k] = _num(inform[lib][k]) if has_inform else float("nan")
        d["redun80"] = redun80.get(lib, float("nan"))
        data[lib] = d
    return data, missing


def collect(evald, species):
    """Ordered [(label, species_dir, data)]; STRICT-aborts on incomplete panels."""
    panels, incomplete = [], []
    for label, sp in species:
        res = load_species(evald, sp)
        if res is None:
            print(f"[skip] {sp}: no inform.tsv yet")
            continue
        data, missing = res
        if len(missing) == len(LIB_ORDER):
            print(f"[skip] {sp}: no RLB variants present in results")
            continue
        if missing:
            print(f"[WARN] {sp}: MISSING result for variants "
                  f"{[DISPLAY.get(l, l) for l in missing]} -> panel would show only "
                  f"{len(LIB_ORDER) - len(missing)}/{len(LIB_ORDER)} bars")
            incomplete.append((sp, missing))
        panels.append((label, sp, data))
    if incomplete and STRICT:
        detail = "; ".join(f"{sp}: missing {[DISPLAY.get(l, l) for l in m]}"
                           for sp, m in incomplete)
        raise SystemExit(
            f"[ABORT] {len(incomplete)} species would render an INCOMPLETE ablation "
            f"panel ({detail}). Run inform + redundancy for the missing variants, or "
            f"set STRICT=False in this script to force a partial figure.")
    return panels


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--evald", required=True,
                    help="the 4_evalD directory (contains 1_inform/ and 2_redun/)")
    ap.add_argument("-s", "--species", action="append", default=[], required=True,
                    help='LABEL=SPECIES_DIRNAME  (repeatable), '
                         'e.g. "O. sativa=Oryza_sativa"')
    ap.add_argument("--out", default="FigS_dimD_ablation_all_species")
    args = ap.parse_args()

    species = []
    for spec in args.species:
        label, _, sp = spec.partition("=")
        species.append((label.strip(), sp.strip()))

    panels = collect(args.evald, species)
    if not panels:
        raise SystemExit("No species with inform.tsv found -- run inform first.")

    nrow, ncol = len(METRICS), len(panels)
    plt.rcParams.update({"font.size": 8.5, "axes.linewidth": 0.7})
    fig, axes = plt.subplots(nrow, ncol, squeeze=False,
                             figsize=(1.9 * ncol + 1.4, 1.05 * nrow + 1.2),
                             sharex=True)

    xpos = range(len(LIB_ORDER))
    for ri, (mid, mlabel, fmt) in enumerate(METRICS):
        rowmax = max((sp[l][mid] for _, _, sp in panels for l in LIB_ORDER
                      if sp[l][mid] == sp[l][mid]), default=1.0)  # nan-safe
        for ci, (slabel, _, sp) in enumerate(panels):
            ax = axes[ri][ci]
            vals = [sp[l][mid] for l in LIB_ORDER]
            # no RLB hero frame -- every bar drawn the same (style spec v3).
            bars = ax.bar(xpos, [0 if v != v else v for v in vals], width=0.72,
                          color=[PALETTE[l] for l in LIB_ORDER], edgecolor="white",
                          linewidth=0.5)
            for b, v in zip(bars, vals):
                if v == v:
                    ax.annotate(fmt.format(v),
                                (b.get_x() + b.get_width() / 2, b.get_height()),
                                xytext=(0, 1.5), textcoords="offset points",
                                ha="center", va="bottom", fontsize=6.5)
                else:
                    # nan: an expected-NA coverage cell -> label it explicitly so
                    # it never reads as a silently missing bar.
                    ax.annotate("NA",
                                (b.get_x() + b.get_width() / 2, 0),
                                xytext=(0, 1.5), textcoords="offset points",
                                ha="center", va="bottom", fontsize=6.0,
                                color="#999999", fontstyle="italic")
            ax.set_ylim(0, rowmax * 1.28 if rowmax > 0 else 1)
            ax.set_yticks([])
            ax.grid(False)   # no grid / auxiliary lines (style spec v2)
            for side in ("top", "right", "left"):
                ax.spines[side].set_visible(False)
            ax.tick_params(length=0)
            if ri == 0:
                ax.set_title(slabel, fontsize=9.5, fontstyle="italic", pad=6)
            if ci == 0:
                ax.set_ylabel(mlabel, rotation=0, ha="right", va="center",
                              fontsize=8.5, labelpad=8)
            if ri == nrow - 1:
                ax.set_xticks(list(xpos))
                ax.set_xticklabels([DISPLAY.get(l, l) for l in LIB_ORDER],
                                   fontsize=8)
            ax.set_xlim(-0.6, len(LIB_ORDER) - 0.4)

    handles = [Patch(facecolor=PALETTE[l], label=DISPLAY.get(l, l)) for l in LIB_ORDER]
    fig.legend(handles=handles, ncol=len(LIB_ORDER), frameon=False,
               loc="upper center", bbox_to_anchor=(0.5, 0.95), fontsize=8.5)
    fig.text(0.02, 0.985, "Dimension D | Library efficiency (RLB 2x2 ablation)",
             ha="left", va="top", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    fig.subplots_adjust(hspace=0.3)
    fig.savefig(args.out + ".png", dpi=300, bbox_inches="tight")
    fig.savefig(args.out + ".pdf", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"[OK] {nrow} metrics x {ncol} species -> {os.path.abspath(args.out)}.png/.pdf")


if __name__ == "__main__":
    main()
