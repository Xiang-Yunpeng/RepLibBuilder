#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RepLibBuilder  -  Dimension E  (evalE)  :  BM_HiTE benchmark
============================================================
Reciprocal length-coverage overlap benchmark, following BM_HiTE
(Hu et al. 2024, Nature Communications 15:5573; github.com/CSU-KangHu/HiTE,
module/lib_evaluation.py). Complements dimension A (BM_RM2, family
reconstruction) and dimension B (BM_EDTA, base-level TP/FP/FN/TN).

CRITERION (BM_HiTE, verbatim from the paper / lib_evaluation.py)
---------------------------------------------------------------
A test fragment T and a reference (gold) fragment S, overlapping by O = |T∩S|
on genome coordinates, are a full-length match at coverage threshold t iff

        O / |S| >= t   AND   O / |T| >= t          ("respectively")

which is algebraically identical to the single-ratio reciprocal overlap

        r = O / max(|T|, |S|)  >=  t

BM_HiTE reports this at THREE thresholds (the multi-threshold design is its
hallmark):  t = 0.80 (traditional) / 0.95 (rough perfect, default) /
0.99 (precise perfect).  There is NO sequence-identity cutoff (identity is
implicit in the RepeatMasker mapping) — that is what distinguishes BM_HiTE
from BM_RM2 (which requires >95% identity / <5% divergence for "Perfect").

WHAT evalE COMPUTES
-------------------
For every fragment we take its BEST reciprocal r against any fragment on the
same chromosome, on BOTH sides:
   * gold side (recall)    : each GOLD fragment vs the TEST index.
   * test side (precision) : each TEST fragment vs the GOLD index
                             (Missed here = false positive OR novel TE).

Two products, both length-weighted where it matters:
  (1) recovery TIERS (mutually exclusive bins of best r), matched to BM_HiTE's
      thresholds:  Perfect99 (>=.99) / Perfect95 (>=.95) / Good80 (>=.80) /
      Partial (0<r<.80) / Missed (no overlap).
  (2) BM_HiTE Sensitivity / Precision / F1 at t in {0.80, 0.95, 0.99},
      length-weighted (bp): Sens(t)=recovered gold bp / total gold bp;
      Prec(t)=matched test bp / total test bp; F1=2PS/(P+S).

INPUT = the GENOME-masked RepeatMasker .out of each library (the SAME .out
dimension B uses). No RepeatMasker re-run; no genome-size / TN term.
Fragments = RAW, whitelist-filtered .out rows (one hit = one fragment).

USAGE
-----
  # compute one species
  python3 evalE.py --gold 1_Public/<sp>/<sp>.fa.out \
      --test HiTE=... EDTA=... RM2=... repair_cluster=... ... \
      --outdir 1_data/<sp> --name <sp>

  # multi-species figure
  python3 evalE.py --plot-multi At=dir Os=dir ... \
      --libs HiTE,EDTA,RM2,repair_cluster --display repair_cluster=RLB \
      --out 2_plotting/Fig_moduleE_core_allspecies.png

Outputs (per --outdir)
  evalE_recovery_tiers.tsv     library, side, Perfect99, Perfect95, Good80, Partial, Missed, total
  evalE_bmhite_metrics.tsv     library, threshold, Sensitivity, Precision, F1  (length-weighted)
  evalE_nonTE_filter_audit.tsv library, class_family_removed, n_rows, n_bp
"""
import argparse
import csv
import os
import sys

# ===========================================================================
# CONFIG  (thresholds match BM_HiTE: 0.80 / 0.95 / 0.99)
# ===========================================================================
# mutually-exclusive tier bins by best reciprocal overlap r; search top-down.
TIER_BREAKS = [
    ("Perfect99", 0.99),   # precise perfect  (BM_HiTE t=0.99)
    ("Perfect95", 0.95),   # rough perfect    (BM_HiTE t=0.95, default)
    ("Good80",    0.80),   # traditional      (BM_HiTE t=0.80 / Wicker 80%)
    ("Partial",   0.00),   # hit but poorly sized
]
TIER_NAMES = [t[0] for t in TIER_BREAKS] + ["Missed"]

# BM_HiTE reporting thresholds (Sens/Prec/F1 computed at each).
BMHITE_THRESHOLDS = [0.80, 0.95, 0.99]

# fraction with best_r >= t = sum of the tier bins whose lower bound >= t.
_TIERS_GE = {t: [name for name, lo in TIER_BREAKS if lo >= t] for t in BMHITE_THRESHOLDS}

# 8-class TE whitelist (class part, uppercased). Non-TE dropped on BOTH sides.
TE_WHITELIST = {"DNA", "LINE", "LTR", "SINE", "PLE", "RC", "RETROPOSON", "UNKNOWN"}

# RLB-full "hero" bar, marked by internal key (independent of cosmetic label).
HERO_KEYS = {"repair_cluster"}

# sequential good -> bad tier palette  (STYLE_SPEC principle 1, dimension E mapping)
#   3 recovery tiers = 3-step green (dark->light), Partial = red, Missed = grey.
TIER_COLORS = {               # v2 soft palette, yellow included (STYLE_SPEC unified quality palette v2)
    "Perfect99": "#4E9E5B",   # soft green   (best)
    "Perfect95": "#8FC98D",   # light green
    "Good80":    "#F2C14E",   # yellow
    "Partial":   "#E8743B",   # coral orange (hit but poorly sized)
    "Missed":    "#C2C2C2",   # soft grey    (no overlap / missed)
}
TIER_LEGEND = {
    "Perfect99": "Perfect (r≥0.99)",
    "Perfect95": "Rough (r≥0.95)",
    "Good80":    "Traditional (r≥0.80)",
    "Partial":   "Partial (r<0.80)",
    "Missed":    "Missed",
}
# text colour for the in-segment count labels (contrast against each tier fill)
TIER_TEXTCOLOR = {
    "Perfect99": "white",     # green       -> white
    "Perfect95": "#333333",   # light green -> dark
    "Good80":    "#333333",   # yellow      -> dark
    "Partial":   "#333333",   # orange      -> dark
    "Missed":    "#333333",   # light grey  -> dark text
}


# ===========================================================================
# PART 1 — parsing  (raw whitelist-filtered .out fragments)
# ===========================================================================
def parse_out(path, include_unknown=True):
    """Parse a RepeatMasker .out file.

    Returns
        frags   : dict chrom -> list of (start0, end0, class_upper)  (TE rows only)
        dropped : dict class_family -> [n_rows, n_bp]  (removed non-TE rows)
        kept    : int  (n TE rows kept)
    """
    frags = {}
    dropped = {}
    kept_rows = 0
    with open(path) as fh:
        for line in fh:
            f = line.split()
            # data rows: SW score is an int, begin/end are ints, >=15 fields
            if len(f) < 15 or not f[0].lstrip("-").isdigit():
                continue
            if not (f[5].isdigit() and f[6].isdigit()):
                continue
            chrom = f[4]
            begin = int(f[5])
            end = int(f[6])
            classfam = f[10]
            cls = classfam.split("/")[0].upper()

            start0, end0 = begin - 1, end          # -> 0-based half-open
            if start0 < 0:
                start0 = 0
            length = end0 - start0

            keep = cls in TE_WHITELIST
            if keep and cls == "UNKNOWN" and not include_unknown:
                keep = False

            if keep:
                frags.setdefault(chrom, []).append((start0, end0, cls))
                kept_rows += 1
            else:
                rec = dropped.setdefault(classfam, [0, 0])
                rec[0] += 1
                rec[1] += length
    return frags, dropped, kept_rows


# ===========================================================================
# PART 2 — reciprocal-overlap tier scoring
# ===========================================================================
def _assign_tier(best_r, had_overlap):
    """Map (best reciprocal overlap, whether any overlap existed) -> tier name."""
    if not had_overlap:
        return "Missed"
    for name, lo in TIER_BREAKS:
        if best_r >= lo:
            return name
    return "Missed"  # unreachable (Partial covers r > 0), kept for safety


# grid bin size (bp). Each fragment is registered in every bin it spans, so an
# overlap query only touches true near-neighbours on that chromosome. This is
# robust to any fragment-length distribution and O(near-neighbours) per query --
# unlike a max-length window, which degrades to O(n) per query when even a few
# long fragments inflate the chromosome's max length (genome-scale .out have
# dense repeat regions with millions of rows).
BIN = 1000


def _build_grid(frags_dict):
    """chrom -> {bin_index -> list of (s, e)}."""
    grid = {}
    for c, lst in frags_dict.items():
        g = {}
        for s, e, *_ in lst:
            b1 = ((e - 1) // BIN) if e > s else (s // BIN)
            for b in range(s // BIN, b1 + 1):
                bucket = g.get(b)
                if bucket is None:
                    g[b] = [(s, e)]
                else:
                    bucket.append((s, e))
        grid[c] = g
    return grid


def _scan_side(query_frags, ref_grid):
    """For every query fragment, best reciprocal overlap vs ref_grid on the same
    chromosome; accumulate per-tier COUNT and BP (query length). Returns dict
    with keys <tier>, <tier>_bp, total, total_bp."""
    counts = {t: 0 for t in TIER_NAMES}
    bp = {t: 0 for t in TIER_NAMES}
    total = 0
    total_bp = 0
    for c, lst in query_frags.items():
        g = ref_grid.get(c)
        for qs, qe, *_ in lst:
            lq = qe - qs
            best_r = 0.0
            had_overlap = False
            if g is not None:
                b1 = ((qe - 1) // BIN) if qe > qs else (qs // BIN)
                for b in range(qs // BIN, b1 + 1):
                    bucket = g.get(b)
                    if not bucket:
                        continue
                    for rs, re_ in bucket:
                        ov = (qe if qe < re_ else re_) - (qs if qs > rs else rs)
                        if ov > 0:
                            had_overlap = True
                            lr = re_ - rs
                            denom = lq if lq > lr else lr    # max(|query|, |ref|)
                            if denom:
                                r = ov / denom
                                if r > best_r:
                                    best_r = r
            tier = _assign_tier(best_r, had_overlap)
            counts[tier] += 1
            bp[tier] += lq
            total += 1
            total_bp += lq
    out = {}
    for t in TIER_NAMES:
        out[t] = counts[t]
        out[t + "_bp"] = bp[t]
    out["total"] = total
    out["total_bp"] = total_bp
    return out


def _recovered_bp_ge(side_row, t):
    """bp of fragments with best_r >= t (sum of tier bins whose lower bound >= t)."""
    return sum(side_row[name + "_bp"] for name in _TIERS_GE[t])


# ===========================================================================
# PART 3 — I/O helpers
# ===========================================================================
def write_tsv(path, header, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(header)
        w.writerows(rows)


def _fmt_count(n):
    """Compact fragment-count label: 63749 -> '63.7k', 3722400 -> '3.72M'."""
    n = int(n)
    if n >= 1_000_000:
        return "%.2fM" % (n / 1e6)
    if n >= 1_000:
        return "%.1fk" % (n / 1e3)
    return str(n)


def _parse_display(spec):
    """'key=Label,key2=Label2' (or space-separated) -> dict."""
    out = {}
    if not spec:
        return out
    for tok in spec.replace(",", " ").split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k.strip()] = v.strip()
    return out


# ===========================================================================
# PART 4 — compute mode
# ===========================================================================
def cmd_compute(args):
    inc_unknown = not args.exclude_unknown
    gold_frags, _, gkept = parse_out(args.gold, include_unknown=inc_unknown)
    n_gold = sum(len(v) for v in gold_frags.values())
    print("[evalE] %s  gold=%s  (%d TE fragments over %d chrom)"
          % (args.name or "", os.path.basename(args.gold), n_gold, len(gold_frags)))

    tests = []
    for item in args.test:
        key, _, p = item.partition("=")
        if not key or not p:
            sys.exit("[evalE] --test needs KEY=path, got: %r" % item)
        fr, drp, kept = parse_out(p, include_unknown=inc_unknown)
        tests.append((key, fr, drp, kept))

    os.makedirs(args.outdir, exist_ok=True)

    gold_grid = _build_grid(gold_frags)   # built once, reused for all test-side scans

    tier_rows = []
    metric_rows = []
    for key, fr, _drp, _kept in tests:
        test_grid = _build_grid(fr)
        gold_side = _scan_side(gold_frags, test_grid)   # recall  : gold vs test
        test_side = _scan_side(fr, gold_grid)           # precision: test vs gold
        gold_side["side"] = "gold"
        test_side["side"] = "test"
        for side_row in (gold_side, test_side):
            tier_rows.append([key, side_row["side"]]
                             + [side_row[t] for t in TIER_NAMES]
                             + [side_row["total"]])
        # BM_HiTE Sens/Prec/F1 at each threshold (length-weighted bp)
        gtot = gold_side["total_bp"] or 1
        ttot = test_side["total_bp"] or 1
        for t in BMHITE_THRESHOLDS:
            sens = _recovered_bp_ge(gold_side, t) / gtot
            prec = _recovered_bp_ge(test_side, t) / ttot
            f1 = (2 * prec * sens / (prec + sens)) if (prec + sens) else 0.0
            metric_rows.append([key, "%.2f" % t, "%.4f" % sens,
                                "%.4f" % prec, "%.4f" % f1])
        pg = 100.0 * (gold_side["Perfect99"] + gold_side["Perfect95"]) / (gold_side["total"] or 1)
        print("    %-20s  rough-perfect recall(r>=.95) = %5.1f%%   Missed = %5.1f%%"
              % (key, pg, 100.0 * gold_side["Missed"] / (gold_side["total"] or 1)))

    write_tsv(os.path.join(args.outdir, "evalE_recovery_tiers.tsv"),
              ["library", "side"] + TIER_NAMES + ["total"], tier_rows)
    write_tsv(os.path.join(args.outdir, "evalE_bmhite_metrics.tsv"),
              ["library", "threshold", "Sensitivity", "Precision", "F1"], metric_rows)

    aud = []
    for key, _fr, drp, kept in tests:
        aud.append([key, "_TE_KEPT_", kept, ""])
        for cf, (nr, nb) in sorted(drp.items()):
            aud.append([key, cf, nr, nb])
    write_tsv(os.path.join(args.outdir, "evalE_nonTE_filter_audit.tsv"),
              ["library", "class_family_removed", "n_rows", "n_bp"], aud)

    print("    -> %s/{evalE_recovery_tiers.tsv, evalE_bmhite_metrics.tsv, "
          "evalE_nonTE_filter_audit.tsv}" % args.outdir)


# ===========================================================================
# PART 5 — plot mode  (multi-species stacked recovery-tier bars)
# ===========================================================================
def _read_species_tsv(d):
    p = os.path.join(d, "evalE_recovery_tiers.tsv")
    if not os.path.isfile(p):
        return None
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _strict_check(species_list, libs_order, display=None, strict=True):
    """Abort loudly if any species is missing a library named in --libs."""
    display = display or {}
    incomplete = []
    for name, rows in species_list:
        present = {r["library"] for r in rows}
        libs = [l for l in libs_order if l in present]
        missing = [l for l in libs_order if l not in present]
        if missing:
            print("[WARN] %s: MISSING %s -> panel would show only %d/%d bars (%s)"
                  % (name, [display.get(l, l) for l in missing],
                     len(libs), len(libs_order), [display.get(l, l) for l in libs]),
                  file=sys.stderr)
            incomplete.append((name, missing))
    if incomplete and strict:
        detail = "; ".join("%s: missing %s" % (sp, [display.get(l, l) for l in m])
                           for sp, m in incomplete)
        raise SystemExit(
            "[ABORT] %d species would render an INCOMPLETE panel (%s). Provide the "
            "missing libraries' .out and re-run compute, or pass --no-strict."
            % (len(incomplete), detail))
    return incomplete


def cmd_plot_multi(args):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams["pdf.fonttype"] = 42   # editable text in vector output
    matplotlib.rcParams["ps.fonttype"] = 42
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    libs_order = [x.strip() for x in args.libs.split(",") if x.strip()]
    display = _parse_display(args.display)

    species_list = []
    for token in args.plot_multi:
        name, _, d = token.partition("=")
        rows = _read_species_tsv(d)
        if rows is None:
            print("[WARN] %s: no evalE_recovery_tiers.tsv in %s" % (name, d),
                  file=sys.stderr)
            continue
        species_list.append((name, rows))
    if not species_list:
        raise SystemExit("[evalE] no species TSVs found for plotting.")

    _strict_check(species_list, libs_order, display, strict=not args.no_strict)

    sides = ["gold", "test"]
    side_label = {"gold": "Recall  (gold side)", "test": "Precision  (test side)"}
    nsp = len(species_list)
    # STYLE_SPEC principle 2: absolute counts, per-species own y-scale -> sharey=False.
    # gold side (all libs share the same gold fragment total) -> 4 equal bars;
    # test side (per-library fragment totals) -> unequal bars; both intended.
    fig, axes = plt.subplots(len(sides), nsp, figsize=(max(2.7 * nsp, 4), 7.4),
                             squeeze=False, sharey=False)

    for ri, side in enumerate(sides):
        for ci, (name, rows) in enumerate(species_list):
            ax = axes[ri][ci]
            ax.grid(False)   # v2 hard rule: remove every gridline / guide line (the white seams between segments are separators, kept)
            by = {(r["library"], r["side"]): r for r in rows}
            xs = [l for l in libs_order if (l, side) in by]
            xlabels = [display.get(l, l) for l in xs]
            totals = [int(by[(l, side)].get("total", 0)) for l in xs]
            bottoms = [0.0] * len(xs)
            for tier in TIER_NAMES:
                # STYLE_SPEC principle 2: bar height = absolute count (not 100*count/total)
                vals = [float(by[(l, side)][tier]) for l in xs]
                ax.bar(range(len(xs)), vals, bottom=bottoms,
                       color=TIER_COLORS[tier], width=0.72,
                       edgecolor="none", zorder=3)
                for xi, v in enumerate(vals):
                    tot = totals[xi] or 1
                    if v > 0 and v >= 0.03 * tot:    # skip thin segments (<3% of bar)
                        ax.text(xi, bottoms[xi] + v / 2.0, _fmt_count(v),
                                ha="center", va="center", fontsize=6.3,
                                color=TIER_TEXTCOLOR[tier], zorder=4)
                bottoms = [b + v for b, v in zip(bottoms, vals)]
            ymax = max(totals) if totals else 1
            ax.set_ylim(0, ymax * 1.06)               # per-subplot count scale
            ax.set_xticks(range(len(xs)))
            ax.set_xticklabels(xlabels, rotation=45, ha="right", fontsize=8)
            ax.tick_params(axis="y", labelsize=7.5)
            ax.margins(x=0.04)
            if ri == 0:
                ax.set_title(name.replace("_", " "), fontsize=9, style="italic")
            if ci == 0:
                ax.set_ylabel(side_label[side] + "\nfragments (count)", fontsize=8.5)
            for s in ("top", "right"):
                ax.spines[s].set_visible(False)
            # with the white bar outlines removed, make sure the black x-axis baseline is drawn above the bars and stays fully visible
            ax.spines["bottom"].set_zorder(10)

    handles = [Patch(facecolor=TIER_COLORS[t], label=TIER_LEGEND[t]) for t in TIER_NAMES]
    fig.legend(handles=handles, loc="lower center", ncol=len(TIER_NAMES),
               frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle("Dimension E — BM_HiTE reciprocal length-coverage overlap "
                 "(r = |Q∩R| / max(|Q|,|R|); tiers at 0.80 / 0.95 / 0.99)",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0.045, 1, 0.965))

    out = args.out
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    stem = out[:-4] if out.lower().endswith(".png") else out
    fig.savefig(stem + ".pdf", bbox_inches="tight")
    print("[evalE] wrote %s and %s.pdf" % (out, stem))


# ===========================================================================
# CLI
# ===========================================================================
def build_parser():
    p = argparse.ArgumentParser(
        description="evalE — BM_HiTE reciprocal length-coverage overlap benchmark.")
    p.add_argument("--gold", help="gold-standard genome RepeatMasker .out")
    p.add_argument("--test", nargs="+", metavar="KEY=OUT",
                   help="test libraries as KEY=path/to/genome.out")
    p.add_argument("--outdir", help="output dir for this species")
    p.add_argument("--name", default="", help="species label (cosmetic)")
    p.add_argument("--exclude-unknown", action="store_true",
                   help="also drop class UNKNOWN fragments (default keeps them)")
    p.add_argument("--genome", help="(ignored; accepted for CLI parity with evalB)")
    p.add_argument("--plot-multi", nargs="+", metavar="LABEL=DIR",
                   help="draw the multi-species figure from per-species dirs")
    p.add_argument("--libs", default="HiTE,EDTA,RM2,repair_cluster",
                   help="comma-separated internal keys to plot, in order")
    p.add_argument("--display", default="repair_cluster=RLB",
                   help="cosmetic legend relabels key=Label,...")
    p.add_argument("--no-strict", action="store_true",
                   help="downgrade STRICT abort to a partial figure")
    p.add_argument("--out", help="output figure path (.png; .pdf also written)")
    return p


def main():
    args = build_parser().parse_args()
    if args.plot_multi:
        if not args.out:
            sys.exit("[evalE] --plot-multi requires --out")
        cmd_plot_multi(args)
    else:
        if not (args.gold and args.test and args.outdir):
            sys.exit("[evalE] compute mode requires --gold, --test, --outdir")
        cmd_compute(args)


if __name__ == "__main__":
    main()
