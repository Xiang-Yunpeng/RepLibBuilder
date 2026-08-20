#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RepLibBuilder V3.0  -  Module B  (clean core)
==============================================
Base-level annotation evaluation, *only* the four counts and three headline
metrics. No per-class, no multi-threshold, no recovery tiers -- the minimal
publishable Module B that exactly mirrors EDTA's lib-test.pl logic.

What it computes
----------------
For every test RepeatMasker .out compared against a gold-standard .out on the
same genome:

    TP = bases called TE by BOTH test and gold
    FP = bases called TE by test but NOT gold
    FN = bases called TE by gold but NOT test
    TN = genome_bp - (TP + FP + FN)

    Sensitivity = TP / (TP + FN)
    Precision   = TP / (TP + FP)
    F1          = 2 * TP / (2 * TP + FP + FN)        # == 2 * P * S / (P + S)

How it gets there (= what lib-test.pl does, in Python)
------------------------------------------------------
1. Parse each .out, keep only rows whose class belongs to the RepLibBuilder
   dictionary's 8-class TE whitelist (DNA / LINE / LTR / SINE / PLE / RC /
   Retroposon / Unknown). Everything else (Simple_repeat, Low_complexity,
   Satellite, rRNA / tRNA / snRNA / ..., ARTEFACT, ...) is dropped on BOTH
   sides. Drops are recorded for the Methods section.
2. Per chromosome, MERGE overlapping/nested rows into non-redundant coverage.
   This is the equivalent of lib-test.pl's `combine_overlap.pl` step; without
   it base-level metrics are mathematically ill-defined for .out files that
   carry overlapping fragments.
3. Take set intersection / set difference of the two coverage lists to recover
   TP / FP / FN; TN comes from genome_bp - union.
4. Plug into the formulas above.

Outputs (in --outdir)
---------------------
    evalB_baselevel_summary.tsv     library, TP, FP, FN, TN, Sens, Prec, F1
    evalB_nonTE_filter_audit.tsv    how much non-TE was removed per library
    Fig_moduleB_bar.{png,pdf}       grouped bar chart of Sens / Prec / F1
                                    (skipped with --no-plot)

Single-species mode (compute + plot)
------------------------------------
    python3 evalB.py \\
        --gold   /path/gold.out \\
        --test   HiTE=t1.out  EDTA=t2.out  RM2=t3.out \\
        --genome /path/genome.fa.fai \\
        --outdir /path/02.evalB

Multi-species mode (plot only; reads previously-written summary TSVs)
---------------------------------------------------------------------
    python3 evalB.py --plot-multi \\
        Arabidopsis=/path/At/02.evalB \\
        Rice=/path/Os/02.evalB \\
        Drosophila=/path/Dm/02.evalB \\
        --out /path/Fig_moduleB.png

The 4+4 project figure convention (CORE + ABLATION)
---------------------------------------------------
The paper draws TWO figures per dimension from the SAME per-species summary
TSVs, selected via --libs and relabelled via --display (labels are cosmetic;
internal keys stay filesystem-safe and never touch a path or the method list):

  * CORE (main): the 3 de novo tools + RLB-full ->
        --libs HiTE,EDTA,RM2,repair_cluster
        --display repair_cluster=RLB
  * ABLATION (supplement): the RLB 2x2 factorial ->
        --libs repair_cluster,repair_nocluster,norepair_cluster,norepair_nocluster
        --display repair_cluster=full,repair_nocluster=rep,\\
                  norepair_cluster=clu,norepair_nocluster=raw
        (full=+repair +cluster=RLB-full; rep=repair-only; clu=cluster-only;
         raw=neither / naive merge)

STRICT guard (default on): if any drawn species is missing a library named in
--libs, plotting ABORTS loudly instead of silently rendering a short (missing-
bar) panel. Pass --no-strict to force a partial figure for a preview.

Dependencies: matplotlib + numpy  (pip install matplotlib numpy)
Everything else is standard library.
"""

import argparse
import csv
import os
import sys


# === The 8 canonical TE classes from the RepLibBuilder dictionary ============
TE_WHITELIST = {"DNA", "LINE", "LTR", "SINE", "PLE", "RC", "RETROPOSON", "UNKNOWN"}


# === .out parsing ============================================================
def parse_out(path):
    """Read a RepeatMasker .out and return:
        frags    : dict  chrom -> list of (start0, end0)   -- TE-only intervals
                                                              (0-based half-open)
        chr_len  : dict  chrom -> int  (length recovered from end + '(left)')
        dropped  : dict  classfam -> [n_rows, n_bp]
                   non-TE rows that the whitelist filtered out, for the audit log
        kept_n   : int   total TE rows kept
    """
    frags, chr_len, dropped, kept = {}, {}, {}, 0
    with open(path) as fh:
        for line in fh:
            f = line.split()
            # data rows: SW score is an int, begin/end are ints, >= 15 fields
            if len(f) < 15 or not f[0].lstrip("-").isdigit():
                continue
            if not (f[5].isdigit() and f[6].isdigit()):
                continue
            chrom = f[4]
            begin, end = int(f[5]), int(f[6])
            left_raw = f[7].strip("()")
            classfam = f[10]
            cls = classfam.split("/")[0].upper()   # 'LTR/Gypsy' -> 'LTR'

            # recover chromosome length: end + "(left)" = full chr length
            try:
                clen = end + int(left_raw)
                if clen > chr_len.get(chrom, 0):
                    chr_len[chrom] = clen
            except ValueError:
                pass

            start0, end0 = max(begin - 1, 0), end       # 1-based incl -> 0-based half-open
            length = end0 - start0

            if cls in TE_WHITELIST:
                frags.setdefault(chrom, []).append((start0, end0))
                kept += 1
            else:
                rec = dropped.setdefault(classfam, [0, 0])
                rec[0] += 1
                rec[1] += length
    return frags, chr_len, dropped, kept


def read_genome_sizes(path):
    """Accept .fai / 2-column 'chrom<TAB>length' tsv / fasta. Return {chrom: bp}."""
    sizes = {}
    if path.endswith((".fa", ".fasta", ".fna")):
        name, ln = None, 0
        with open(path) as fh:
            for line in fh:
                if line.startswith(">"):
                    if name is not None:
                        sizes[name] = ln
                    name = line[1:].split()[0]; ln = 0
                else:
                    ln += len(line.strip())
        if name is not None:
            sizes[name] = ln
    else:
        with open(path) as fh:
            for line in fh:
                p = line.split()
                if len(p) >= 2 and p[1].isdigit():
                    sizes[p[0]] = int(p[1])
    return sizes


# === Interval arithmetic =====================================================
# These three functions are the Python equivalent of lib-test.pl's
# combine_overlap.pl + substract_parallel.pl + count_mask.pl pipeline.
def merge(intervals):
    """Sort and collapse overlapping/touching intervals -> non-redundant coverage.
    Equivalent to lib-test.pl's combine_overlap.pl."""
    if not intervals:
        return []
    iv = sorted(intervals)
    out = [list(iv[0])]
    for s, e in iv[1:]:
        if s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def total_len(merged):
    return sum(e - s for s, e in merged)


def intersect_len(a, b):
    """Total length of the intersection of two merged interval lists."""
    i = j = res = 0
    while i < len(a) and j < len(b):
        lo = a[i][0] if a[i][0] > b[j][0] else b[j][0]
        hi = a[i][1] if a[i][1] < b[j][1] else b[j][1]
        if lo < hi:
            res += hi - lo
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return res


def base_level(test_frags, gold_frags, genome_bp):
    """Compute TP/FP/FN/TN + Sens/Prec/F1 for one library vs the gold standard.
    Per chromosome: merge each side, then test_bp / gold_bp / TP via set ops.
    Sum across chromosomes; derive the rest with the standard formulas."""
    chroms = set(test_frags) | set(gold_frags)
    TP = test_bp = gold_bp = 0
    for c in chroms:
        tm = merge(test_frags.get(c, []))
        gm = merge(gold_frags.get(c, []))
        test_bp += total_len(tm)
        gold_bp += total_len(gm)
        TP += intersect_len(tm, gm)
    FP = test_bp - TP
    FN = gold_bp - TP
    TN = max(genome_bp - (TP + FP + FN), 0)   # clamp; happens only if genome_bp
                                              # slightly underestimated (e.g. .fai missing a contig)
    sens = TP / (TP + FN) if (TP + FN) else 0.0
    prec = TP / (TP + FP) if (TP + FP) else 0.0
    f1   = 2 * prec * sens / (prec + sens) if (prec + sens) else 0.0
    return dict(TP=TP, FP=FP, FN=FN, TN=TN,
                Sensitivity=sens, Precision=prec, F1=f1)


# === Plotting (grouped bars: 3 metrics x N libraries) ========================
# HiTE-paper-style palette. Colours are assigned per *method name* (stable across
# panels) so a method keeps one colour everywhere; unrecognised names fall back to
# the cycling PALETTE. EDTA / RM2 / HiTE reuse the exact hues from the HiTE figure.
METHOD_COLORS = {
    "EDTA":           "#A7CFEA",   # light blue
    "RM2":            "#2BA199",   # teal
    "REPEATMODELER2": "#2BA199",
    "HITE":           "#E15A4E",   # red / coral
    "RLB":            "#34568B",   # navy   (RepLibBuilder; our method)
    "RLB_REPBASE":    "#EFA94A",   # orange (RepLibBuilder + Repbase)
    "RS":             "#34568B",   # RepeatScout (kept for parity, unused here)
    "EARLGREY":       "#EFA94A",
    # ---- RLB 2x2 ablation display names (see --display in the ABLATION figure)
    "FULL":           "#34568B",   # +repair +cluster = RLB-full  (navy, hero)
    "REP":            "#5B8FB0",   # repair-only  (+repair -cluster)
    "CLU":            "#88B04B",   # cluster-only (-repair +cluster)
    "RAW":            "#BFBFBF",   # neither / naive merge (-repair -cluster)
}
# Internal keys (= RM output dir names) whose bar is the RLB-full "hero" and gets
# the thicker outline highlight in BOTH figures. Kept as filesystem-safe keys so
# the highlight never depends on a cosmetic DISPLAY label.
HERO_KEYS = {"repair_cluster"}
PALETTE   = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860"]
HERO_EDGE = "#014F7A"            # darker-blue thicker outline for the RLB hero
                                 # (NOT a black frame, per style spec)
BAR_SEAM  = "white"             # thin seam between flush bars within a group
METRICS_PLOT  = ["Sensitivity", "Precision", "F1"]        # keys in the summary TSV
METRIC_LABELS = ["Sensitivity", "Precision", "F1-score"]  # x-axis labels (HiTE style)


def _import_mpl():
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        # editable text in the PDF/PS (TrueType, not outlines) -- style spec
        matplotlib.rcParams["pdf.fonttype"] = 42
        matplotlib.rcParams["ps.fonttype"] = 42
        import matplotlib.pyplot as plt
        return np, plt
    except ImportError as e:
        sys.exit(f"ERROR: need matplotlib + numpy ({e}). pip install matplotlib numpy")


def _build_color_map(libs, display=None):
    """Stable colour per library across panels, keyed by the *display* name so a
    method keeps one colour everywhere. Known display names (EDTA / RM2 / HiTE /
    RLB / full / rep / clu / raw / ...) get their fixed HiTE-style hue; anything
    unrecognised falls back to the cycling PALETTE. `libs` are the internal
    filesystem-safe keys; `display` maps key -> cosmetic label."""
    display = display or {}
    cm, k = {}, 0
    for lib in libs:
        key = display.get(lib, lib).upper()
        if key in METHOD_COLORS:
            cm[lib] = METHOD_COLORS[key]
        else:
            cm[lib] = PALETTE[k % len(PALETTE)]
            k += 1
    return cm


def _bar_panel(ax, summary_rows, libs, cm, np, show_ylabel=True, display=None):
    """One panel: x = the three metrics, grouped bars per library. HiTE-paper look:
    bars sit flush within a metric group, value printed vertically above each bar.
    `libs` are internal filesystem-safe keys; `display` (key -> label) renames the
    LEGEND entry only, never the lookup key or the hero-highlight decision."""
    display = display or {}
    lut = {r["library"]: r for r in summary_rows}
    present = [l for l in libs if l in lut]
    x = np.arange(len(METRICS_PLOT))
    n = max(len(present), 1)
    W = 0.82                       # group span; <1 leaves a gap *between* metric groups
    width = W / n                  # bars sit flush against each other within a group
    for i, lib in enumerate(present):
        vals = [float(lut[lib][m]) for m in METRICS_PLOT]
        off = (i - (n - 1) / 2) * width
        # no RLB hero frame -- every bar drawn the same (style spec v3): a thin
        # white seam so flush bars stay separable within a metric group.
        bars = ax.bar(x + off, vals, width, color=cm[lib],
                      edgecolor="none",
                      label=display.get(lib, lib), zorder=3)
        for b, v in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, v + 0.012, f"{v:.4f}",
                    ha="center", va="bottom", rotation=90,
                    fontsize=6.2, clip_on=False)
    ax.set_xticks(x); ax.set_xticklabels(METRIC_LABELS, fontsize=8)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylim(0, 1.20)
    ax.tick_params(axis="y", labelsize=8)
    if show_ylabel:
        ax.set_ylabel("Score", fontsize=10)
    ax.margins(x=0.02)
    # no grid / auxiliary lines — clean journal background (style spec v2)
    ax.grid(False)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.7); ax.spines["bottom"].set_linewidth(0.7)
    ax.spines["bottom"].set_zorder(10)  # draw black baseline above bars, fully visible


def plot_bars(species_list, out_base, libs_order=None, display=None):
    """species_list = [(species_name, [summary_row_dicts]), ...].
       One panel per species, laid out in a SINGLE ROW (HiTE-paper style) so the
       panels stay compact as species are added; shared bottom legend.
       PNG + PDF written to out_base.{png,pdf}.

       libs_order : explicit list of internal library keys giving the bar/legend
                    order (the CORE or ABLATION subset). If None, the union of all
                    libraries found is used, RLB family last (legacy behaviour).
       display    : key -> cosmetic legend label (applied to labels/colour only)."""
    np, plt = _import_mpl()
    plt.rcParams["font.family"] = "sans-serif"
    display = display or {}
    if libs_order:
        # honour the caller's exact CORE/ABLATION order; do NOT reshuffle.
        libs = list(libs_order)
    else:
        # union of libraries, RLB family last for legend / draw order (legacy)
        libs = []
        for _, rows in species_list:
            for r in rows:
                if r["library"] not in libs:
                    libs.append(r["library"])
        libs = ([l for l in libs if "RLB" not in l.upper()]
                + [l for l in libs if "RLB" in l.upper()])
    cm = _build_color_map(libs, display)

    n_sp = len(species_list)
    panel_w = 3.15                       # per-species panel width; lower = tighter
    fig_w = max(panel_w * n_sp + 0.4, 5.0)
    fig, axes = plt.subplots(1, n_sp, figsize=(fig_w, 4.6), squeeze=False)
    axes = axes[0]
    for i, (name, rows) in enumerate(species_list):
        ax = axes[i]
        _bar_panel(ax, rows, libs, cm, np, show_ylabel=(i == 0), display=display)
        ax.set_title(name.replace("_", " "), fontstyle="italic",
                     fontweight="bold", fontsize=11, pad=8)

    # compact spacing between species panels (the "tighter" look requested)
    fig.subplots_adjust(wspace=0.16, bottom=0.17, top=0.90, left=0.065, right=0.985)

    h, lbl = axes[0].get_legend_handles_labels()
    fig.legend(h, lbl, frameon=False, ncol=len(libs), fontsize=8.5,
               loc="lower center", bbox_to_anchor=(0.5, 0.01),
               handlelength=1.1, handleheight=1.1, columnspacing=1.8)

    for ext in ("png", "pdf"):
        fig.savefig(f"{out_base}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


# === Helpers / IO ============================================================
def _label_path(tok):
    if "=" in tok:
        a, b = tok.split("=", 1); return a, b
    return os.path.basename(os.path.dirname(os.path.dirname(tok))) or tok, tok


def _write_tsv(path, header, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


# === Sub-commands ============================================================
def cmd_compute(args):
    print(f"[gold] {args.gold}", file=sys.stderr)
    gold_frags, gold_clen, gold_drop, gold_kept = parse_out(args.gold)

    tests = []
    all_clen = dict(gold_clen)
    for tok in args.test:
        lab, p = _label_path(tok)
        print(f"[test] {lab}: {p}", file=sys.stderr)
        fr, cl, dr, kept = parse_out(p)
        for c, l in cl.items():
            if l > all_clen.get(c, 0):
                all_clen[c] = l
        tests.append((lab, p, fr, dr, kept))

    # genome size for TN
    if args.genome:
        sizes = read_genome_sizes(args.genome)
        genome_bp = sum(sizes.values())
        print(f"[genome] {genome_bp:,} bp  [--genome ({len(sizes)} seqs)]", file=sys.stderr)
    else:
        genome_bp = sum(all_clen.values())
        print(f"[genome] {genome_bp:,} bp  [derived from .out ({len(all_clen)} seqs)]", file=sys.stderr)
        print("[warn] supplying --genome (a .fai) gives an exact TN.", file=sys.stderr)

    os.makedirs(args.outdir, exist_ok=True)

    # audit
    audit = []
    for cls, (n, bp) in sorted(gold_drop.items(), key=lambda x: -x[1][1]):
        audit.append(["GOLD", cls, n, bp])
    audit.append(["GOLD", "_TE_KEPT_", gold_kept, ""])
    for lab, _, _, dr, kept in tests:
        for cls, (n, bp) in sorted(dr.items(), key=lambda x: -x[1][1]):
            audit.append([lab, cls, n, bp])
        audit.append([lab, "_TE_KEPT_", kept, ""])
    _write_tsv(os.path.join(args.outdir, "evalB_nonTE_filter_audit.tsv"),
               ["library", "class_family_removed", "n_rows", "n_bp"], audit)

    # core metrics
    summ_rows = []
    for lab, _, fr, _, _ in tests:
        m = base_level(fr, gold_frags, genome_bp)
        summ_rows.append([lab, m["TP"], m["FP"], m["FN"], m["TN"],
                          f"{m['Sensitivity']:.4f}", f"{m['Precision']:.4f}", f"{m['F1']:.4f}"])
    _write_tsv(os.path.join(args.outdir, "evalB_baselevel_summary.tsv"),
               ["library", "TP", "FP", "FN", "TN", "Sensitivity", "Precision", "F1"], summ_rows)

    # console table
    print("\n=== Module B  ·  base-level vs gold ===", file=sys.stderr)
    print(f"{'library':<14}{'Sens':<8}{'Prec':<8}{'F1':<8}", file=sys.stderr)
    for r in summ_rows:
        print(f"{r[0]:<14}{r[5]:<8}{r[6]:<8}{r[7]:<8}", file=sys.stderr)

    if not args.no_plot:
        sp_name = args.name or "this species"
        rows_dict = [{"library": r[0], "Sensitivity": r[5], "Precision": r[6], "F1": r[7]}
                     for r in summ_rows]
        out_base = os.path.join(args.outdir, "Fig_moduleB_bar")
        plot_bars([(sp_name, rows_dict)], out_base)
        print(f"\nPlot: {out_base}.png / .pdf", file=sys.stderr)

    print(f"\nOutputs in: {args.outdir}", file=sys.stderr)


def _parse_display(tokens):
    """['repair_cluster=RLB', 'x=y', ...] or a single comma-joined string
    'repair_cluster=RLB,repair_nocluster=rep' -> {key: label}."""
    disp = {}
    if not tokens:
        return disp
    flat = []
    for t in tokens:
        flat.extend(p for p in t.split(",") if p)
    for p in flat:
        if "=" not in p:
            sys.exit(f"--display expects key=label tokens, got: {p}")
        k, v = p.split("=", 1)
        disp[k] = v
    return disp


def _strict_check(species_list, libs_order, display=None, strict=True):
    """Guard against silently rendering a short (missing-bar) panel.

    species_list = [(name, [row_dicts]), ...] where each row has a 'library'.
    Verify every species carries EVERY library named in libs_order. On a missing
    library print a [WARN]; if any species is incomplete AND strict, ABORT with a
    loud [ABORT]. Mirrors evalA's collect() idiom. Returns the list of
    (species, missing_keys) so callers/tests can inspect it. Cosmetic display
    names are used only in the messages, never for the membership test."""
    display = display or {}
    incomplete = []
    for name, rows in species_list:
        present = {r["library"] for r in rows}
        libs = [l for l in libs_order if l in present]
        missing = [l for l in libs_order if l not in present]
        if missing:
            print(f"[WARN] {name}: MISSING {[display.get(l, l) for l in missing]} "
                  f"-> panel would show only {len(libs)}/{len(libs_order)} bars "
                  f"({[display.get(l, l) for l in libs]})", file=sys.stderr)
            incomplete.append((name, missing))
    if incomplete and strict:
        detail = "; ".join(f"{sp}: missing {[display.get(l, l) for l in m]}"
                           for sp, m in incomplete)
        raise SystemExit(
            f"[ABORT] {len(incomplete)} species would render an INCOMPLETE panel "
            f"({detail}). Provide the missing libraries' .out and re-run the "
            f"compute step, or pass --no-strict to force a partial figure.")
    return incomplete


def cmd_plot_multi(args):
    species_list = []
    for tok in args.plot_multi:
        if "=" not in tok:
            sys.exit(f"--plot-multi expects Label=dir, got: {tok}")
        name, d = tok.split("=", 1)
        tsv = os.path.join(d, "evalB_baselevel_summary.tsv")
        if not os.path.isfile(tsv):
            sys.exit(f"missing: {tsv}  (run single-species mode first to generate it)")
        with open(tsv) as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        species_list.append((name, rows))

    display   = _parse_display(args.display)
    libs_order = [l for l in (args.libs.split(",") if args.libs else []) if l]
    # STRICT missing-bar guard: only meaningful when the caller fixed the lib set.
    if libs_order:
        _strict_check(species_list, libs_order, display, strict=args.strict)

    out_base = os.path.splitext(args.out)[0] if args.out else "Fig_moduleB_bar"
    plot_bars(species_list, out_base,
              libs_order=(libs_order or None), display=display)
    print(f"Wrote {out_base}.png / .pdf", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(
        description="RepLibBuilder Module B - base-level Sens / Prec / F1 + bar chart",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    # single-species (compute + plot)
    ap.add_argument("--gold",    help="gold-standard RepeatMasker .out")
    ap.add_argument("--test",    nargs="+", help="test .out files: 'Label=path' or just path")
    ap.add_argument("--genome",  help="genome sizes: .fai / 2-col tsv / fasta")
    ap.add_argument("--outdir",  help="output directory (e.g. .../evaluate/02.evalB)")
    ap.add_argument("--name",    help="species label printed on the figure title")
    ap.add_argument("--no-plot", action="store_true", help="skip the bar chart")
    # multi-species (plot only)
    ap.add_argument("--plot-multi", nargs="+",
                    help="plot-only mode: list of Label=dir (each dir holds evalB_baselevel_summary.tsv)")
    ap.add_argument("--out",     help="output figure path for --plot-multi mode")
    ap.add_argument("--libs",    help="comma-separated internal library keys to draw, in order "
                                      "(CORE: HiTE,EDTA,RM2,repair_cluster ; "
                                      "ABLATION: repair_cluster,repair_nocluster,"
                                      "norepair_cluster,norepair_nocluster). "
                                      "Omit to auto-discover (legacy).")
    ap.add_argument("--display", nargs="+",
                    help="key=label pairs (comma- or space-separated) renaming the LEGEND only, "
                         "e.g. 'repair_cluster=RLB' or "
                         "'repair_cluster=full,repair_nocluster=rep,norepair_cluster=clu,"
                         "norepair_nocluster=raw'. Never changes a path or the lib membership test.")
    ap.add_argument("--no-strict", dest="strict", action="store_false",
                    help="allow a partial figure when a species is missing a --libs library "
                         "(default: STRICT -> abort loudly on any missing bar).")
    ap.set_defaults(strict=True)
    args = ap.parse_args()

    if args.plot_multi:
        cmd_plot_multi(args)
    elif args.gold and args.test and args.outdir:
        cmd_compute(args)
    else:
        ap.error("Provide single-species (--gold + --test + --outdir) "
                 "OR multi-species plotting (--plot-multi).")


if __name__ == "__main__":
    main()
