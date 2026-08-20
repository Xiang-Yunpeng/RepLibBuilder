#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Gold-side aggregation of the reverse m6: one row per gold-standard LINE, showing how much of it the fragments of the test library cover.

Usage: gold_side_table.py <gold_vs_LINE.m6> <LINE_query.tsv> <gold.fa> <out_dir>

★ This reverse m6 has been a dead file all along in the SINE pipeline
  The SINE pipeline ran the reverse blastn just the same (gold as query, test library as subject),
  but no script anywhere in the repository ever read it. The SINE failure mode is "too long", for
  which taking the query's own length as the denominator is enough; the LINE failure mode is
  "too short / truncated", and the question "into how many pieces was one real LINE broken, how
  long is each, and can they be put back together into the whole element" is directly measurable
  only in the direction where gold is the query.

★ Do not get the direction backwards
  Forward LINE_vs_gold.m6: qseqid = test-library sequence, sseqid = gold-standard entry.
  Reverse gold_vs_LINE.m6: qseqid = gold-standard entry, sseqid = test-library sequence. This
  script reads the reverse one, so the coverage intervals are taken from qstart/qend (which land
  on the gold entry) and the source is determined from sseqid.
  For the order of the 15 columns see <species>/1_blastn/columns.txt (written out by FMT in run_blastn.sh).

★ gold_len is trusted from gold.fa alone, never from the qlen in the m6
  A gold-standard LINE that no fragment hit at all simply never appears in the m6, and "not a
  single base of this gold LINE is covered" is exactly the kind of information that must be
  reported. Such entries have to appear in the table, with 0 in every coverage column.

★ The source is read from the source column of LINE_query.tsv instead of parsing the ID prefix all over again
  IDs look like <source>_<diagnostic tag>_<name>#LINE/<superfamily>, but the parsing rule was
  already settled once in extract_line.py, and parsing it a second time here would just be one
  more implementation free to drift.

Outputs:
  gold_side.tsv          one row per gold-standard LINE: per-source fragment count / union coverage / best single-fragment coverage / median fragment length
  gold_side_summary.tsv  one row per source: number of gold entries covered, median coverage, and the count and fraction of "full-length restored"
"""
import os
import sys
from collections import defaultdict

TARGET_CLASS = "LINE"

ORDER = ("Repbase", "Dfam", "HiTE", "EDTA", "RM2")

# "Full-length restored": a single fragment covers 80% or more of this gold entry.
# ★ The 0.80 shares its origin with MIN_COV in classify_line.py / evalC (BM_RLB tier-80); the same
#   number is taken deliberately so that "full-length restored" here can be read directly against
#   the gold_cov threshold of bm_rlb_tier80.tsv -- the only difference being that tier-80 also
#   demands query-side coverage >= 0.80 and ident >= 80%, while only gold-side coverage matters here.
FULL_COV_CUT = 0.80

# ★ The pitfall of a copy-level gold standard (Arabidopsis)
#   TAIR10 is a copy-level annotation rather than a consensus library; its LINE median is only
#   302 bp and most of its entries are shorter than 500 bp.
#   A 300 bp fragment covering a 302 bp gold entry drives cov_best close to 1.0, and by
#   FULL_COV_CUT that gets recorded as "full-length restored" -- but what has been restored is a
#   copy that was incomplete to begin with, not a complete LINE.
#   This script alters no criterion and no number; it only lays the pitfall out in the open:
#     (1) when the median gold-standard LINE length falls below SHORT_GOLD_MED, a warning is printed on stdout;
#     (2) the summary table carries the two columns med_gold_len_covered and n_full_shortgold,
#         making it directly visible how much of "full-length restored" is propped up by short gold entries.
SHORT_GOLD_LEN = 500
SHORT_GOLD_MED = 500     # ★ Same value, same origin as GOLD_MED_MIN in summarize.py: deciding
                         #   "this library is a copy-level annotation and not a consensus library"
                         #   rests on one single criterion across the whole pipeline.
                         #   Measured, only Arabidopsis triggers it (median 302); rice 1991 /
                         #   zebrafish 4196 / maize 6588 / fruit fly 4662 all stay clear.

# When one fragment produces several HSPs on the same gold entry, the merged span can exceed the
# fragment's own length (internal multi-copy / tandem structure); cov_best is then "pieced together"
# and does not mean the fragment really is that long. Anything beyond this multiple is counted and reported.
MULTI_HSP_TOL = 1.10


def gold_class(ident):
    """The class is taken exactly as in classify_line.py: after '#', before '/'."""
    label = ident.partition("#")[2]
    cls = label.partition("/")[0]
    return cls if cls else "Unknown"


def read_gold_lens(path):
    """Count every entry's length from gold.fa itself. The ID is the part before the first whitespace (Arabidopsis headers carry a suffix after a space)."""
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

    ★ Same semantics as merge_len() in classify_line.py: adjacent bases count as contiguous
      (s <= ce + 1), i.e. [1,10] and [11,20] merge into [1,20] with no spurious 1 bp seam left.
      A second implementation is deliberately written here (accumulating a list of intervals rather
      than adding up while scanning), so that the two cross-validate each other.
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
        print("Usage: gold_side_table.py <gold_vs_LINE.m6> <LINE_query.tsv> <gold.fa> <out_dir>")
        sys.exit(2)
    m6, meta_tsv, gold_fa, outdir = sys.argv[1:5]

    if not os.path.exists(m6):
        print("ERROR: the reverse m6 does not exist: %s" % m6)
        print("      step 4 of run_blastn.sh either never ran or did not finish, so this step has no input. Aborted.")
        sys.exit(1)

    # ---- Gold standard: keep only entries of class LINE, lengths counted from the fasta itself ----
    all_lens = read_gold_lens(gold_fa)
    gold_len = {g: n for g, n in all_lens.items() if gold_class(g) == TARGET_CLASS}
    n_gold_line = len(gold_len)
    print("Gold-standard library: %d entries, of which class %s: %d" % (len(all_lens), TARGET_CLASS, n_gold_line))
    if n_gold_line == 0:
        print("ERROR: the gold-standard library holds no entry of class %s, so gold-side aggregation is out of the question. Aborted."
              % TARGET_CLASS)
        sys.exit(1)

    med_gold = median(list(gold_len.values()))
    print("  gold-standard %s length: median %.0f bp, shorter than %d bp: %d entries"
          % (TARGET_CLASS, med_gold, SHORT_GOLD_LEN,
             sum(1 for n in gold_len.values() if n < SHORT_GOLD_LEN)))
    if med_gold < SHORT_GOLD_MED:
        print("  WARNING: the median gold-standard %s length is only %.0f bp (< %d); this is most likely a copy-level annotation rather than a consensus library."
              % (TARGET_CLASS, med_gold, SHORT_GOLD_MED))
        print("        On such a gold standard the cov_best and 'full-length restored' of this table run systematically high --")
        print("        a fragment covering a gold copy that was already incomplete is not the same as restoring a complete LINE.")
        print("        For this species use only the columns that do not depend on the full gold length, such as n_frag / fragment length; the coverage columns must be down-weighted.")

    # ---- Query-set metadata: source and the fragment's own length ----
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
        print("  WARNING: the query set contains sources outside the source list (%s); this table has no columns for them, so the fragments concerned are ignored."
              % ", ".join("%s(%d entries)" % (s, n_query[s]) for s in odd_src))

    # ---- Read the reverse m6: qseqid is a gold-standard entry, sseqid is a test-library fragment ----
    src_spans = defaultdict(list)      # (gold, source) -> gold-side intervals
    frag_spans = defaultdict(list)     # (gold, frag)   -> gold-side intervals
    gold_frags = defaultdict(set)      # (gold, source) -> set of fragment ids
    hit_frags = defaultdict(set)       # source -> ids of fragments that hit a gold-standard LINE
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

    print("Reverse m6: %d rows, of which skipped because the gold entry is not of class %s: %d rows, and skipped because the fragment is not in the query set: %d rows"
          % (n_row, TARGET_CLASS, n_skip_class, n_skip_unknown))
    if n_skip_unknown:
        print("  WARNING: %d rows carry an sseqid that is absent from LINE_query.tsv, so their source cannot be determined; they have been discarded."
              % n_skip_unknown)
        print("        This should not happen under normal circumstances -- the blastn database was built from LINE_query.fa itself.")
    if len_mismatch:
        print("  WARNING: %d rows have an m6 qlen that disagrees with the gold.fa length (affecting %d gold-standard %s entries)."
              % (len(len_mismatch), len(set(len_mismatch)), TARGET_CLASS))
        print("        Known cause: blastn simply deletes non-IUPAC characters (X, for instance), which shifts the coordinate system leftwards.")
        print("        This table uses the fasta length as the denominator, so the coverage of those entries is slightly underestimated.")

    os.makedirs(outdir, exist_ok=True)

    # ---- Aggregate gold-standard LINEs one entry at a time ----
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
        print("  WARNING: %d gold-standard %s entries have length 0 in the fasta; their coverage columns are all written as 0."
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

    # ---- Aggregate by source ----
    # Medians are always taken over the gold entries this source actually covered: counting the
    # uncovered ones as 0 would make the median reflect only how big the gold standard is, not how
    # well it was covered. The number of uncovered entries has a column of its own, so nothing is hidden.
    # med_frag_len is the exception: it is the median over the deduplicated fragments that hit a
    # gold-standard LINE, independent of gold, so that it does not turn into a "median of medians".
    with open(os.path.join(outdir, "gold_side_summary.tsv"), "w") as fh:
        fh.write("source\tn_query_line\tn_frag_hit\tn_gold_line\tn_gold_line_covered\t"
                 "frac_gold_line_covered\tmed_cov_union\tmed_cov_best\tmed_frag_len\t"
                 "med_gold_len_covered\tn_full_restored\tfrac_full_of_covered\t"
                 "frac_full_of_all\tn_full_shortgold\n")
        for src in ORDER:
            if not n_query.get(src):
                continue
            cov = [r for r in rows if r["n_frag"][src] > 0]
            full = [r for r in cov if r["cov_best"][src] >= FULL_COV_CUT]
            short_full = [r for r in full if r["gold_len"] < SHORT_GOLD_LEN]
            fh.write("%s\t%d\t%d\t%d\t%d\t%.3f\t%s\t%s\t%s\t%s\t%d\t%s\t%.3f\t%d\n" % (
                src, n_query[src], len(hit_frags.get(src, ())), n_gold_line, len(cov),
                len(cov) / n_gold_line,
                fmt(median([r["cov_union"][src] for r in cov]), "%.3f"),
                fmt(median([r["cov_best"][src] for r in cov]), "%.3f"),
                fmt(median([frag_len[x] for x in hit_frags.get(src, ())]), "%.0f"),
                fmt(median([r["gold_len"] for r in cov]), "%.0f"),
                len(full),
                fmt(len(full) / len(cov) if cov else None, "%.3f"),
                len(full) / n_gold_line,
                len(short_full)))

    n_any = sum(1 for r in rows if r["n_frag_total"] > 0)
    print("OK: gold-standard %s entries: %d, covered by at least one source: %d (%.1f%%)"
          % (TARGET_CLASS, n_gold_line, n_any, 100.0 * n_any / n_gold_line))
    for src in ORDER:
        if not n_query.get(src):
            continue
        cov = [r for r in rows if r["n_frag"][src] > 0]
        full = [r for r in cov if r["cov_best"][src] >= FULL_COV_CUT]
        short_full = [r for r in full if r["gold_len"] < SHORT_GOLD_LEN]
        print("  %-8s covers %4d entries / median cov_union %s / median cov_best %s / full-length restored %d (of which short gold %d)"
              % (src, len(cov),
                 fmt(median([r["cov_union"][src] for r in cov]), "%.3f"),
                 fmt(median([r["cov_best"][src] for r in cov]), "%.3f"),
                 len(full), len(short_full)))
    if n_multi_hsp:
        print("  NOTE: for %d (gold, fragment) pairs the cov_best is pieced together from several HSPs, the pieced length exceeding"
              % n_multi_hsp)
        print("        %.2f times the fragment's own length -- that is internal multi-copy structure of the fragment aligning repeatedly to the same gold entry,"
              % MULTI_HSP_TOL)
        print("        not evidence that the fragment really is that long. Exclude such cases when citing cov_best.")


if __name__ == "__main__":
    main()
