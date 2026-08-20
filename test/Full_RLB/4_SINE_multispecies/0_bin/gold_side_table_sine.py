#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Gold-side aggregation of the reverse m6: one row per gold standard SINE, showing how much of it the
sequences of the test library cover.

Usage: gold_side_table_sine.py <gold_vs_SINE.m6> <SINE_query.tsv> <gold.fa> <output directory>

* This script is the SINE version of 5_check_LINE/0_bin/gold_side_table.py
  The logic is copied line by line; only three things were changed: TARGET_CLASS switched to SINE, the
  class names in the comments, and the short-gold guard (see the short-gold guard comment below -- the
  500 bp figure does not hold for SINEs).

* The reverse m6 of the SINE pipeline had been a dead file all along
  The SINE pipeline did run the reverse blastn (gold as query, test library as subject), but before this
  script no script had ever read it. The forward set (denominator = the length of the query itself) only
  answers "how much of this test library sequence is true SINE"; it cannot answer the reverse question:
  how many test library sequences hit one true SINE, how much of it they cover "stitched together"
  (cov_union), and how much "the single best one" covers (cov_best).
  The failure mode of SINEs is overextension, so the reading here is the opposite of the LINE side:
    cov_best close to cov_union and both close to 1 = one overlong false SINE swallowing the whole true SINE;
    cov_union clearly above cov_best              = the true SINE was broken into several pieces, which is
                                                    why stitching is needed.
  Both situations show up on the forward table as "high coverage"; only the direction with gold as query
  can separate them.

* Do not get the direction backwards
  Forward SINE_vs_gold.m6: qseqid = test library sequence, sseqid = gold standard entry.
  Reverse gold_vs_SINE.m6: qseqid = gold standard entry, sseqid = test library sequence. This script reads
  the reverse one, so the coverage intervals are taken from qstart/qend (which fall on the gold), and the
  source is determined from sseqid.
  For the order of the 15 columns see <species>/1_blastn/columns.txt (written out by FMT in run_blastn.sh).

* gold_len is trusted only from gold.fa, never from the qlen in the m6
  A gold standard SINE that no sequence hit at all simply does not appear in the m6, and "not a single base
  of this gold SINE is covered" is exactly the kind of information that has to be reported. Such entries must
  appear in the table, with 0 in every coverage column.

* The source is read from the source column of SINE_query.tsv rather than parsing the ID prefix a second time
  IDs look like <source>_<diagnostic tag>_<name>#SINE/<superfamily>, but the parsing rules were already
  settled once in extract_sine.py, and repeating the parse here would just be one more implementation free
  to drift.

* The variable names frag / fragment are carried over from the LINE version
  On the LINE side a "fragment" is literally that (a true LINE broken into several pieces); on the SINE side
  what hits the gold is usually one overlong sequence, so calling it a "fragment" is a misnomer. The names are
  deliberately left unchanged so that the two scripts can be diffed line by line; when reading the table, take
  frag to mean "a sequence in the test library that hits this gold entry".

Outputs:
  gold_side.tsv          one row per gold standard SINE: number of hitting sequences, union coverage, best single coverage and median length of the hitting sequences, all per source
  gold_side_summary.tsv  one row per source: number of gold entries covered, median coverage, and the count and fraction of "full-length restoration"
"""
import os
import sys
from collections import defaultdict

TARGET_CLASS = "SINE"

ORDER = ("Repbase", "Dfam", "HiTE", "EDTA", "RM2")

# "Full-length restoration": a single fragment covers 80% or more of this gold entry.
# * The 0.80 has the same origin as MIN_COV in classify_sine.py / evalC (BM_RLB tier-80); the same number is
#   used deliberately so that the "full-length restoration" of this table can be compared directly with the
#   gold_cov threshold of bm_rlb_tier80.tsv -- the only difference being that tier-80 additionally requires
#   query-side coverage >= 0.80 and ident >= 80%, whereas here only gold-side coverage is considered.
FULL_COV_CUT = 0.80

# * Short-gold guard: the 500 bp figure belongs to the LINE version and is not carried over here
#   The LINE version uses 500 bp for two things at once, and on the SINE side both have to be re-decided:
#
#   (1) SHORT_GOLD_LEN -- "this gold entry is so short that a cov_best close to 1.0 is no achievement"
#       A full-length LINE is 5-7 kb, so anything below 500 bp must be a remnant. A full-length SINE is only
#       80-500 bp to begin with, so carrying over 500 would flag almost every gold standard SINE in all three
#       species (Arabidopsis 517/522, rice 239/239, zebrafish 15/18) as a short gold, and n_full_shortgold
#       would degenerate into a copy of n_full_restored, leaving no information at all.
#       Changed to 150 bp: the tRNA head of a tRNA-derived SINE alone takes up 70-80 bp, and anything shorter
#       cannot hold head + body + tail, so such entries are essentially truncated copies rather than full-length
#       consensus sequences. In practice this number does separate the three species -- Arabidopsis 269/522
#       (52%), rice 44/239 (18%), zebrafish 0/18 (0%) -- which is exactly the split between the copy-level
#       TAIR10 and the two consensus libraries.
#
#   (2) SHORT_GOLD_MED of the LINE version -- "this library is a copy-level annotation rather than a consensus library"
#       This criterion fails structurally on SINEs: full-length SINEs are short to begin with, so even a low
#       median length may still be a perfectly normal consensus library (the SINEs of the zebrafish Repbase have
#       a median of 360 bp and are genuine full-length consensus sequences). Judging the nature of a library from
#       the median length of its SINEs simply does not work.
#       But "copy-level or consensus-level" is a property of **this gold file**, not of any one class, and on
#       LINEs it is measurable (full-length LINEs are kb-scale, so a low median means they have been chopped up).
#       So this script measures the median LINE length in the same gold.fa, with the criterion still 500 bp --
#       the same value and the same origin as GOLD_MED_MIN in the LINE version's gold_side_table.py and
#       summarize.py, so the whole pipeline still has only one criterion; it has merely been moved to the class
#       on which it holds.
#       Observed: the LINE median of Arabidopsis TAIR10 is 302 bp and triggers it (so its SINE-side coverage
#       columns must be down-weighted), while rice 1991 and zebrafish 4196 do not trigger it.
SHORT_GOLD_LEN = 150
COPY_LEVEL_PROBE_CLASS = "LINE"
COPY_LEVEL_MED_MIN = 500

# When a single fragment produces several HSPs on the same gold entry, the merged length may exceed the length of
# the fragment itself (internal multi-copies / tandem repeats); in that case cov_best is "stitched together" and does
# not mean the fragment really is that long. Anything exceeding this factor is counted and reported.
MULTI_HSP_TOL = 1.10


def gold_class(ident):
    """The class is taken the same way as in classify_sine.py: after '#' and before '/'."""
    label = ident.partition("#")[2]
    cls = label.partition("/")[0]
    return cls if cls else "Unknown"


def read_gold_lens(path):
    """Count the length of each entry from gold.fa itself. The ID is the part before the first whitespace
    (Arabidopsis headers carry a suffix after a space)."""
    lens = {}
    ident = None
    cur = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if ident is not None:
                    lens[ident] = cur
                ident = line[1:].split()[0]
                cur = 0
            else:
                cur += len(line.strip())
    if ident is not None:
        lens[ident] = cur
    return lens


def merge_spans(spans):
    """Union of intervals; returns (list of merged intervals, total bases).

    * Same semantics as merge_len() in classify_sine.py: adjacent bases count as contiguous (s <= ce + 1),
      i.e. [1,10] and [11,20] merge into [1,20], leaving no spurious 1 bp seam.
      A second implementation is written here on purpose (accumulating a list of intervals rather than adding
      as it scans), so that the two implementations cross-validate each other.
    """
    merged = []
    for s, e in sorted(spans):
        if merged and s <= merged[-1][1] + 1:
            if e > merged[-1][1]:
                merged[-1][1] = e
        else:
            merged.append([s, e])
    return merged, sum(e - s + 1 for s, e in merged)


def median(vals):
    """Median; an empty list returns None. For an even count, the mean of the middle two."""
    if not vals:
        return None
    v = sorted(vals)
    n = len(v)
    if n % 2:
        return float(v[n // 2])
    return (v[n // 2 - 1] + v[n // 2]) / 2.0


def fmt(val, spec):
    return spec % val if val is not None else "NA"


def main():
    if len(sys.argv) != 5:
        print("Usage: gold_side_table_sine.py <gold_vs_SINE.m6> <SINE_query.tsv> <gold.fa> <output directory>")
        sys.exit(2)
    m6, meta_tsv, gold_fa, outdir = sys.argv[1:5]

    if not os.path.exists(m6):
        print("Error: the reverse m6 does not exist: %s" % m6)
        print("       Step 4 of run_blastn.sh was not run or did not finish, so this step has no input. Aborted.")
        sys.exit(1)

    # ---- Gold standard: keep only entries of class SINE, lengths counted from the fasta itself ----
    all_lens = read_gold_lens(gold_fa)
    gold_len = {g: n for g, n in all_lens.items() if gold_class(g) == TARGET_CLASS}
    n_gold_sine = len(gold_len)
    print("Gold standard library: %d entries, of which class %s: %d entries" % (len(all_lens), TARGET_CLASS, n_gold_sine))
    if n_gold_sine == 0:
        print("Error: the gold standard library contains no entry of class %s, so gold-side aggregation is meaningless. Aborted."
              % TARGET_CLASS)
        sys.exit(1)

    med_gold = median(list(gold_len.values()))
    print("  Gold standard %s lengths: median %.0f bp, shorter than %d bp: %d entries"
          % (TARGET_CLASS, med_gold, SHORT_GOLD_LEN,
             sum(1 for n in gold_len.values() if n < SHORT_GOLD_LEN)))
    # Copy-level or consensus-level is judged from the median LINE length of the same gold.fa (reasoning in the short-gold guard comment (2) at the top).
    probe = [n for g, n in all_lens.items() if gold_class(g) == COPY_LEVEL_PROBE_CLASS]
    med_probe = median(probe)
    if med_probe is None:
        print("  Note: this gold standard contains no entry of class %s, so whether it is copy-level or consensus-level cannot be determined;"
              % COPY_LEVEL_PROBE_CLASS)
        print("        please down-weight the coverage columns of this table yourself.")
    elif med_probe < COPY_LEVEL_MED_MIN:
        print("  Warning: the %s median length of this gold standard is only %.0f bp (< %d), which most likely means a copy-level annotation rather than a consensus library."
              % (COPY_LEVEL_PROBE_CLASS, med_probe, COPY_LEVEL_MED_MIN))
        print("        If the library is copy-level, its %s entries are incomplete copies too -- cov_best and"
              % TARGET_CLASS)
        print("        'full-length restoration' in this table will be systematically inflated: covering a gold copy")
        print("        that was incomplete to begin with does not mean a complete %s was restored." % TARGET_CLASS)
        print("        For this species use only columns such as n_frag / fragment length that do not depend on the gold full length; the coverage columns must be down-weighted.")
    else:
        print("  The %s median length of this gold standard is %.0f bp (>= %d), so it is treated as a consensus library and the coverage columns are usable."
              % (COPY_LEVEL_PROBE_CLASS, med_probe, COPY_LEVEL_MED_MIN))

    # ---- Query set metadata: source and the fragment's own length ----
    frag_src = {}
    frag_len = {}
    n_query = defaultdict(int)
    with open(meta_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            frag_src[f[0]] = f[1]
            frag_len[f[0]] = int(f[5])
            n_query[f[1]] += 1

    odd_src = sorted(s for s in n_query if s not in ORDER)
    if odd_src:
        print("  Warning: the query set contains sources outside the source list (%s); this table has no columns for them and the corresponding fragments are ignored."
              % ", ".join("%s(%d entries)" % (s, n_query[s]) for s in odd_src))

    # ---- Read the reverse m6: qseqid is the gold standard entry, sseqid is the test library fragment ----
    src_spans = defaultdict(list)      # (gold, source) -> gold-side intervals
    frag_spans = defaultdict(list)     # (gold, frag)   -> gold-side intervals
    gold_frags = defaultdict(set)      # (gold, source) -> set of fragment ids
    hit_frags = defaultdict(set)       # source -> fragment ids that have hit a gold standard SINE
    n_row = 0
    n_skip_class = 0
    n_skip_unknown = 0
    len_mismatch = []
    with open(m6) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 15:
                continue
            n_row += 1
            g, frag = f[0], f[1]
            if g not in gold_len:
                n_skip_class += 1
                continue
            src = frag_src.get(frag)
            if src is None:
                n_skip_unknown += 1
                continue
            qs, qe = int(f[7]), int(f[8])
            span = (min(qs, qe), max(qs, qe))
            src_spans[(g, src)].append(span)
            frag_spans[(g, frag)].append(span)
            gold_frags[(g, src)].add(frag)
            hit_frags[src].add(frag)
            if int(f[13]) != gold_len[g]:
                len_mismatch.append(g)

    print("Reverse m6: %d rows, of which: gold not of class %s -> %d rows skipped, fragment not in the query set -> %d rows skipped"
          % (n_row, TARGET_CLASS, n_skip_class, n_skip_unknown))
    if n_skip_unknown:
        print("  Warning: %d rows have an sseqid that is not in SINE_query.tsv, so their source cannot be determined; they were discarded."
              % n_skip_unknown)
        print("        This should not happen under normal circumstances -- the blastn database was built from SINE_query.fa itself.")
    if len_mismatch:
        print("  Warning: %d rows have an m6 qlen inconsistent with the gold.fa length (involving %d gold standard %s entries)."
              % (len(len_mismatch), len(set(len_mismatch)), TARGET_CLASS))
        print("        Known cause: blastn simply deletes non-IUPAC characters (such as X), shifting the coordinate system left.")
        print("        This table uses the fasta length as the denominator, so the coverage of these entries is slightly underestimated.")

    os.makedirs(outdir, exist_ok=True)

    # ---- Per gold standard SINE summary ----
    n_multi_hsp = 0
    n_zero_len = 0
    rows = []
    for g in sorted(gold_len, key=lambda x: (-gold_len[x], x)):
        glen = gold_len[g]
        rec = {"gold_id": g, "gold_class": gold_class(g), "gold_len": glen,
               "n_frag": {}, "cov_union": {}, "cov_best": {}, "frag_med": {}}
        all_spans = []
        for src in ORDER:
            frags = sorted(gold_frags.get((g, src), ()))
            rec["n_frag"][src] = len(frags)
            if not frags or glen == 0:
                rec["cov_union"][src] = 0.0
                rec["cov_best"][src] = 0.0
                rec["frag_med"][src] = None
                continue
            spans = src_spans[(g, src)]
            all_spans.extend(spans)
            rec["cov_union"][src] = merge_spans(spans)[1] / glen
            best = 0
            for frag in frags:
                _, bp = merge_spans(frag_spans[(g, frag)])
                if bp > frag_len[frag] * MULTI_HSP_TOL:
                    n_multi_hsp += 1
                if bp > best:
                    best = bp
            rec["cov_best"][src] = best / glen
            rec["frag_med"][src] = median([frag_len[x] for x in frags])
        rec["n_frag_total"] = sum(rec["n_frag"].values())
        rec["cov_union_all"] = merge_spans(all_spans)[1] / glen if all_spans else 0.0
        if glen == 0:
            n_zero_len += 1
        rows.append(rec)
    if n_zero_len:
        print("  Warning: %d gold standard %s entries have length 0 in the fasta; their coverage columns are all written as 0."
              % (n_zero_len, TARGET_CLASS))

    with open(os.path.join(outdir, "gold_side.tsv"), "w") as fh:
        fh.write("gold_id\tgold_class\tgold_len\tn_frag_total\tcov_union_all\t"
                 + "\t".join("n_frag_" + s for s in ORDER) + "\t"
                 + "\t".join("cov_union_" + s for s in ORDER) + "\t"
                 + "\t".join("cov_best_" + s for s in ORDER) + "\t"
                 + "\t".join("frag_med_len_" + s for s in ORDER) + "\n")
        for r in rows:
            fh.write("%s\t%s\t%d\t%d\t%.3f\t%s\t%s\t%s\t%s\n" % (
                r["gold_id"], r["gold_class"], r["gold_len"],
                r["n_frag_total"], r["cov_union_all"],
                "\t".join(str(r["n_frag"][s]) for s in ORDER),
                "\t".join("%.3f" % r["cov_union"][s] for s in ORDER),
                "\t".join("%.3f" % r["cov_best"][s] for s in ORDER),
                "\t".join(fmt(r["frag_med"][s], "%.0f") for s in ORDER)))

    # ---- Summary by source ----
    # Medians are always taken over the gold entries that source actually covered: counting the uncovered ones as 0
    # would make the median reflect only how large the gold standard is, not how well it was covered. The number of
    # uncovered entries has a column of its own, so nothing is hidden.
    # med_frag_len is the exception: it is the median over the deduplicated "fragments that have hit a gold standard
    # SINE" and has nothing to do with the gold, so that it does not become a "median of medians".
    with open(os.path.join(outdir, "gold_side_summary.tsv"), "w") as fh:
        fh.write("source\tn_query_sine\tn_frag_hit\tn_gold_sine\tn_gold_sine_covered\t"
                 "frac_gold_sine_covered\tmed_cov_union\tmed_cov_best\tmed_frag_len\t"
                 "med_gold_len_covered\tn_full_restored\tfrac_full_of_covered\t"
                 "frac_full_of_all\tn_full_shortgold\n")
        for src in ORDER:
            if not n_query.get(src):
                continue
            cov = [r for r in rows if r["n_frag"][src] > 0]
            full = [r for r in cov if r["cov_best"][src] >= FULL_COV_CUT]
            short_full = [r for r in full if r["gold_len"] < SHORT_GOLD_LEN]
            fh.write("%s\t%d\t%d\t%d\t%d\t%.3f\t%s\t%s\t%s\t%s\t%d\t%s\t%.3f\t%d\n" % (
                src, n_query[src], len(hit_frags.get(src, ())), n_gold_sine, len(cov),
                len(cov) / n_gold_sine,
                fmt(median([r["cov_union"][src] for r in cov]), "%.3f"),
                fmt(median([r["cov_best"][src] for r in cov]), "%.3f"),
                fmt(median([frag_len[x] for x in hit_frags.get(src, ())]), "%.0f"),
                fmt(median([r["gold_len"] for r in cov]), "%.0f"),
                len(full),
                fmt(len(full) / len(cov) if cov else None, "%.3f"),
                len(full) / n_gold_sine,
                len(short_full)))

    n_any = sum(1 for r in rows if r["n_frag_total"] > 0)
    print("OK: gold standard %s: %d entries, %d covered by at least one source (%.1f%%)"
          % (TARGET_CLASS, n_gold_sine, n_any, 100.0 * n_any / n_gold_sine))
    for src in ORDER:
        if not n_query.get(src):
            continue
        cov = [r for r in rows if r["n_frag"][src] > 0]
        full = [r for r in cov if r["cov_best"][src] >= FULL_COV_CUT]
        short_full = [r for r in full if r["gold_len"] < SHORT_GOLD_LEN]
        print("  %-8s covered %4d entries / median cov_union %s / median cov_best %s / full-length restoration %d entries (of which %d short gold)"
              % (src, len(cov),
                 fmt(median([r["cov_union"][src] for r in cov]), "%.3f"),
                 fmt(median([r["cov_best"][src] for r in cov]), "%.3f"),
                 len(full), len(short_full)))
    if n_multi_hsp:
        print("  Note: for %d (gold, fragment) pairs the cov_best was stitched together from several HSPs, the stitched length exceeding"
              % n_multi_hsp)
        print("        %.2f times the fragment's own length -- that is internal multi-copies of the fragment aligning repeatedly to the same gold entry,"
              % MULTI_HSP_TOL)
        print("        and does not mean the fragment really is that long. Exclude such cases when citing cov_best.")


if __name__ == "__main__":
    main()
