#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent verification of the results in one species directory of 5_check_LINE. Takes a different implementation path from the main scripts.

Usage: verify_line.py <species_dir> <merged.fa> <gold.fa>

Species directory layout: 0_extract/ 1_blastn/ 2_classify/ 3_gold_side/ 4_verify/

★ How independence is guaranteed
  The main script classify_line.py uses interval merging (merge_len); this script uses the
  position-set method throughout (each interval expanded into integer positions, then unioned).
  The criterion functions (assign_strict/assign_gold) are likewise rewritten from scratch here,
  following classify_line.py's docstring and code, without importing a single function from the
  main script. The only thing taken from the main script's source is the **numeric value** of the
  five cutoffs (read as text, not imported), because per its docstring GOLD_COV_CUT is a
  placeholder awaiting calibration and hard-coding it here would produce spurious failures once
  calibration happens; the values read in are printed out for a human to check.

Verification items (1-8 adapted from 2_check_SINE/3_verify/verify_sine.py, 9-13 are LINE-specific):
   1. LINE_query.fa matches LINE_query.tsv entry by entry in count / ID / length, and each entry's class really is LINE
   2. Extraction completeness: the number of class-LINE entries in the merged library == the size of the query set (headers recounted independently);
      plus an explicit confirmation that PLE and Retroposon were not swept in (both are classes of their own under this taxonomy)
   3. Every qseqid in the m6 belongs to the query set
   4. line_bp / other_bp / any_bp and every bp_<class> column of coverage.tsv recomputed entry by entry with the position-set method
      (those 10 bp_ columns double as a check against column misalignment in the table-writing format string)
   5. The counts and bp of buckets.tsv equal the totals from coverage.tsv (both the strict and the gold block),
      n_E_truncated in the strict block is identically 0, and no source was silently dropped by the order list
   6. best_gold/best_aln/best_ident traced back to the single highest-scoring HSP;
      best_gold_cov/best_gold_len recomputed from subject-side position sets
   7. dom_class / dom_bp / dom_tie recomputed, ties must be awarded to non-LINE
   8. The gold-standard library contains entries of class LINE (if 0, the main script must abort), and their lengths reported as a five-number summary
   9. max_gold_cov / gold_len / gold_len_ratio / n_gold_line_hits recomputed independently
      (union of the subject-side intervals of LINE_vs_gold.m6 / slen)
  10. bucket_strict / bucket_gold recomputed entry by entry with this script's own implementation of the criteria
  11. Hard invariant: any row whose bucket_gold is E_truncated must have bucket_strict == A_true_LINE
      (E is carved out of A, so this item simultaneously verifies that "E is inserted ahead of A" was implemented correctly)
  12. gold_side.tsv (if present) has as many rows as there are gold-standard LINEs, and every cov_union column lies within [0,1]
  13. Every has_partner=YES row of bm_rlb_tier80.tsv has gold_cov >= 0.80
      (proof that the threshold really is in force, and a reminder that the range of this column is structurally clamped)
"""
import os
import re
import sys
from collections import defaultdict

TARGET_CLASS = "LINE"

# The two neighbouring categories that are classes of their own under this taxonomy; neither should be swept into the LINE query set
SIBLING_CLASSES = ("PLE", "Retroposon")

BUCKETS_GOLD = ["A_true_LINE", "E_truncated", "B1_chimeric", "B2_overextended",
                "C_mislabeled", "D_unresolved"]
SOURCE_ORDER = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]

# the ratio columns of coverage.tsv are written with %.3f; this is the rounding slack allowed when comparing recomputed values against them
EPS = 0.0011
# best_ident is written with %.1f, and the main script derives it as nident/length while this script uses blastn's pident column
IDENT_EPS = 0.15

# Default cutoff values (identical to the constant block of classify_line.py; fallback when the source cannot be read)
DEFAULT_CUTS = {"LINE_BP_MIN": 80.0, "LINE_FRAC_CUT": 0.50,
                "OTHER_FRAC_CUT": 0.50, "ANY_FRAC_CUT": 0.50,
                "GOLD_COV_CUT": 0.50}

FAIL = 0


def check(name, ok, detail=""):
    global FAIL
    if ok:
        print("OK   %s %s" % (name, detail))
    else:
        FAIL += 1
        print("FAIL: %s %s" % (name, detail))


def seq_class(ident):
    """Take the normalized class from the first field of the header. Same convention as extract_line.py: case-sensitive whole-string equality."""
    return ident.partition("#")[2].partition("/")[0]


def gold_class(sseqid):
    """The class of a gold-standard entry; an empty label becomes Unknown (aligned with the bucket column names of classify_line.py)."""
    cls = sseqid.partition("#")[2].partition("/")[0]
    return cls if cls else "Unknown"


def iter_headers(path):
    """Yield the first field of each header only, never the sequence (the merged library is large; no need to pull bases into memory)."""
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                yield line[1:].split()[0]


def read_fasta_len(path):
    """Yield (first field of the header, sequence length)."""
    ident, n = None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if ident is not None:
                    yield ident, n
                ident, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if ident is not None:
        yield ident, n


def iter_m6(path):
    """Yield the split m6 fields, skipping rows with too few columns (same convention as classify_line.py's load())."""
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 15:
                yield f


def span_bp(spans):
    """Position-set method: expand every interval into integer positions, then take the union.

    Deliberately not the interval-merging method of the main script (merge_len); the two agreeing
    is what shows the merging logic was not written wrong.
    """
    pos = set()
    for s, e in spans:
        pos.update(range(s, e + 1))
    return len(pos)


def five(vals):
    """Five-number summary, nearest-rank method. Can differ by one rank from the main script's linear interpolation on even sample sizes; for reporting only."""
    if not vals:
        return None
    v = sorted(vals)
    n = len(v)
    return [v[int(round(p * (n - 1)))] for p in (0.0, 0.25, 0.50, 0.75, 1.0)]


def read_cuts(path):
    """Take the cutoff values out of the source text of classify_line.py. Text only, never imported."""
    cuts = dict(DEFAULT_CUTS)
    if not os.path.exists(path):
        return cuts, "classify_line.py not found, using defaults"
    with open(path) as fh:
        for line in fh:
            m = re.match(r"^([A-Z_]+)\s*=\s*([0-9.]+)\s*(#.*)?$", line.rstrip("\n"))
            if m and m.group(1) in cuts:
                cuts[m.group(1)] = float(m.group(2))
    return cuts, "read from " + path


def load_tsv(path):
    """Read a tsv with a header row; return (column name -> index, list of data rows)."""
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                rows.append(line.rstrip("\n").split("\t"))
    return {c: i for i, c in enumerate(head)}, rows


def main():
    if len(sys.argv) != 4:
        print("Usage: verify_line.py <species_dir> <merged.fa> <gold.fa>")
        sys.exit(2)
    sp, merged, gold = sys.argv[1], sys.argv[2], sys.argv[3]

    p_fa = os.path.join(sp, "0_extract", "LINE_query.fa")
    p_tsv = os.path.join(sp, "0_extract", "LINE_query.tsv")
    p_m6 = os.path.join(sp, "1_blastn", "LINE_vs_gold.m6")
    p_cov = os.path.join(sp, "2_classify", "coverage.tsv")
    p_buk = os.path.join(sp, "2_classify", "buckets.tsv")
    p_t80 = os.path.join(sp, "2_classify", "bm_rlb_tier80.tsv")
    p_gs = os.path.join(sp, "3_gold_side", "gold_side.tsv")
    p_cls = os.path.join(os.path.dirname(os.path.abspath(__file__)), "classify_line.py")

    lack = [p for p in (p_fa, p_tsv, p_m6, p_cov, p_buk, p_t80) if not os.path.exists(p)]
    if lack:
        print("ERROR: required files are missing, cannot verify:")
        for p in lack:
            print("      " + p)
        sys.exit(1)

    cuts, src_note = read_cuts(p_cls)
    print("Species directory: %s" % sp)
    print("Cutoffs (%s): LINE_BP_MIN=%.0f LINE_FRAC_CUT=%.2f OTHER_FRAC_CUT=%.2f "
          "ANY_FRAC_CUT=%.2f GOLD_COV_CUT=%.2f"
          % (src_note, cuts["LINE_BP_MIN"], cuts["LINE_FRAC_CUT"],
             cuts["OTHER_FRAC_CUT"], cuts["ANY_FRAC_CUT"], cuts["GOLD_COV_CUT"]))
    print()

    # ---- 1. consistency between LINE_query.fa and LINE_query.tsv ----
    fa = dict(read_fasta_len(p_fa))
    t_idx, t_rows = load_tsv(p_tsv)
    tsv_len = {r[t_idx["seq_id"]]: int(r[t_idx["length"]]) for r in t_rows}
    tsv_cls = {r[t_idx["seq_id"]]: r[t_idx["class"]] for r in t_rows}

    check("fasta entry count == tsv row count", len(fa) == len(t_rows),
          "(%d vs %d)" % (len(fa), len(t_rows)))
    check("fasta ID set == tsv ID set", set(fa) == set(tsv_len),
          "(fasta only %d, tsv only %d)"
          % (len(set(fa) - set(tsv_len)), len(set(tsv_len) - set(fa))))
    bad_len = [k for k in fa if tsv_len.get(k) != fa[k]]
    check("lengths agree entry by entry", not bad_len, "%d mismatched" % len(bad_len))
    bad_fa_cls = [k for k in fa if seq_class(k) != TARGET_CLASS]
    check("the class in every fasta header really is %s" % TARGET_CLASS, not bad_fa_cls,
          "%d not so" % len(bad_fa_cls))
    bad_tsv_cls = [k for k, c in tsv_cls.items() if c != TARGET_CLASS]
    check("the class column of the tsv is %s throughout" % TARGET_CLASS, not bad_tsv_cls,
          "%d not so" % len(bad_tsv_cls))

    # ---- 2. extraction completeness + PLE/Retroposon not swept in ----
    n_merged = 0
    merged_line = set()
    n_line_hdr = 0
    by_src = defaultdict(int)
    sib_ids = {c: set() for c in SIBLING_CLASSES}
    for ident in iter_headers(merged):
        n_merged += 1
        cls = seq_class(ident)
        if cls == TARGET_CLASS:
            n_line_hdr += 1
            merged_line.add(ident)
            by_src[ident.split("_", 1)[0]] += 1
        elif cls in sib_ids:
            sib_ids[cls].add(ident)
    print("Independent recount: %d entries in the merged library, of which class %s: %d %s"
          % (n_merged, TARGET_CLASS, n_line_hdr, dict(by_src)))
    check("merged-library %s count == query-set count" % TARGET_CLASS, n_line_hdr == len(fa),
          "(%d vs %d)" % (n_line_hdr, len(fa)))
    check("merged-library %s ID set == query-set ID set" % TARGET_CLASS,
          merged_line == set(fa), "(symmetric difference %d)" % len(merged_line ^ set(fa)))
    for c in SIBLING_CLASSES:
        inter = sib_ids[c] & set(fa)
        check("%s was not swept into the query set" % c, not inter,
              "(merged library holds %s %d, %d leaked in)" % (c, len(sib_ids[c]), len(inter)))

    # ---- first pass over LINE_vs_gold.m6 ----
    qids = set()
    nrow = 0
    qspans = defaultdict(lambda: defaultdict(list))   # query -> gold class -> query-side intervals
    sspans_line = defaultdict(list)                   # (query, gold-standard LINE entry) -> subject-side intervals
    slen = {}                                         # gold-standard entry -> slen
    top = {}                                          # query -> (highest bitscore, [HSPs at that score])
    for f in iter_m6(p_m6):
        nrow += 1
        q, s = f[0], f[1]
        qids.add(q)
        cls = gold_class(s)
        qs, qe = int(f[7]), int(f[8])
        ss, se = int(f[9]), int(f[10])
        qspans[q][cls].append((min(qs, qe), max(qs, qe)))
        slen[s] = int(f[14])
        if cls == TARGET_CLASS:
            sspans_line[(q, s)].append((min(ss, se), max(ss, se)))
        bits = float(f[12])
        rec = (s, int(f[4]), float(f[2]), abs(qe - qs) + 1)   # entry / alignment columns / pident / query span
        cur = top.get(q)
        if cur is None or bits > cur[0]:
            top[q] = (bits, [rec])
        elif bits == cur[0]:
            cur[1].append(rec)

    # ---- 3. where the qseqids of the m6 belong ----
    check("every qseqid of the m6 is inside the query set", qids <= set(fa),
          "m6 holds %d queries / %d rows in total / %d out of range" % (len(qids), nrow, len(qids - set(fa))))

    # ---- recompute query-side coverage with the position-set method ----
    per_bp = {}
    other_re = {}
    any_re = {}
    for q, per in qspans.items():
        per_bp[q] = {c: span_bp(v) for c, v in per.items()}
        other_re[q] = span_bp([x for c, v in per.items() if c != TARGET_CLASS for x in v])
        any_re[q] = span_bp([x for v in per.values() for x in v])

    # ---- 4. line_bp / other_bp / any_bp ----
    idx, cov_rows = load_tsv(p_cov)
    check("coverage.tsv row count == query-set entry count", len(cov_rows) == len(fa),
          "(%d vs %d)" % (len(cov_rows), len(fa)))
    m_line, m_other, m_any = [], [], []
    for r in cov_rows:
        q = r[idx["seq_id"]]
        if int(r[idx["line_bp"]]) != per_bp.get(q, {}).get(TARGET_CLASS, 0):
            m_line.append(q)
        if int(r[idx["other_bp"]]) != other_re.get(q, 0):
            m_other.append(q)
        if int(r[idx["any_bp"]]) != any_re.get(q, 0):
            m_any.append(q)
    check("line_bp agrees with the position-set recomputation", not m_line, "%d mismatched" % len(m_line))
    check("other_bp agrees with the position-set recomputation", not m_other, "%d mismatched" % len(m_other))
    check("any_bp agrees with the position-set recomputation", not m_any, "%d mismatched" % len(m_any))

    # every bp_<class> column is recomputed entry by entry too: that write in coverage.tsv carries 28 format specifiers, and this item catches column misalignment
    bp_cols = [c for c in idx if c.startswith("bp_")]
    m_percls = []
    for r in cov_rows:
        q = r[idx["seq_id"]]
        for c in bp_cols:
            if int(r[idx[c]]) != per_bp.get(q, {}).get(c[3:], 0):
                m_percls.append("%s:%s" % (q, c))
    check("every bp_<class> column agrees with the position-set recomputation", not m_percls,
          "checked %d columns %s, %d mismatches %s"
          % (len(bp_cols), [c[3:] for c in bp_cols], len(m_percls), m_percls[:5]))
    # gold classes that occur in the m6 but have no matching bp_ column in coverage.tsv: they enter
    # other_bp/any_bp only and stay invisible in the decomposition of where the bases went.
    # Not counted as a failure, but it has to be reported.
    seen = set()
    for per in qspans.values():
        seen.update(per)
    invisible = sorted(seen - set(c[3:] for c in bp_cols))
    print("gold classes occurring in the m6: %d; without a bp_ column (entering other/any only): %d: %s"
          % (len(seen), len(invisible), invisible if invisible else "none"))

    # ---- 5. buckets.tsv agrees with the totals of coverage.tsv ----
    cnt = defaultdict(lambda: defaultdict(lambda: defaultdict(int)))
    n_src = defaultdict(int)
    bp_src = defaultdict(int)
    for r in cov_rows:
        src = r[idx["source"]]
        n_src[src] += 1
        bp_src[src] += int(r[idx["qlen"]])
        cnt["strict"][src][r[idx["bucket_strict"]]] += 1
        cnt["gold"][src][r[idx["bucket_gold"]]] += 1
    b_idx, b_rows = load_tsv(p_buk)
    bad_b = []
    n_total_strict = 0
    for f in b_rows:
        key, src = f[b_idx["judgement"]], f[b_idx["source"]]
        if key == "strict":
            n_total_strict += int(f[b_idx["n_total"]])
        if int(f[b_idx["n_total"]]) != n_src[src] or int(f[b_idx["bp_total"]]) != bp_src[src]:
            bad_b.append("%s/%s n_total|bp_total" % (key, src))
        for b in BUCKETS_GOLD:
            if int(f[b_idx["n_" + b]]) != cnt[key][src][b]:
                bad_b.append("%s/%s %s" % (key, src, b))
    check("buckets.tsv agrees with the totals of coverage.tsv", not bad_b,
          "%d mismatches %s" % (len(bad_b), bad_b[:5]))
    n_e_strict = sum(int(f[b_idx["n_E_truncated"]]) for f in b_rows
                     if f[b_idx["judgement"]] == "strict")
    check("n_E_truncated of the strict block is identically 0", n_e_strict == 0, "(actually %d)" % n_e_strict)
    check("no source is silently dropped by the order list of buckets.tsv",
          n_total_strict == len(cov_rows),
          "(strict block n_total sums to %d vs %d rows in coverage.tsv; sources present in coverage: %s)"
          % (n_total_strict, len(cov_rows), sorted(n_src)))

    # ---- 6. best_gold / best_aln / best_ident traced back to the single highest-scoring HSP ----
    #    best_aln counts alignment columns, gap columns on the query side included, so it may be
    #    slightly larger than qlen; the hard invariant is that the HSP's query span <= qlen and
    #    its number of alignment columns >= that query span.
    bad_top, over = [], []
    for r in cov_rows:
        q = r[idx["seq_id"]]
        qlen_r = int(r[idx["qlen"]])
        if r[idx["best_gold"]] == ".":
            if q in top:
                bad_top.append(q)
            continue
        if q not in top:
            bad_top.append(q)
            continue
        cand = [h for h in top[q][1] if h[0] == r[idx["best_gold"]]]
        hit = [h for h in cand
               if int(r[idx["best_aln"]]) == h[1]
               and abs(float(r[idx["best_ident"]]) - h[2]) <= IDENT_EPS]
        if not hit:
            bad_top.append(q)
            continue
        h = hit[0]
        if h[3] > qlen_r or h[1] < h[3]:
            bad_top.append(q)
        if h[1] > qlen_r:
            over.append(h[1] / qlen_r)
    check("best_gold/best_aln/best_ident come from a single highest-scoring HSP", not bad_top,
          "%d do not" % len(bad_top))
    check("any excess of best_aln over qlen can only be gap columns (ratio < 1.5)",
          all(x < 1.5 for x in over),
          "%d exceed, largest ratio %.3f" % (len(over), max(over) if over else 1.0))

    # ---- 6b. best_gold_cov / best_gold_len: a second pass over the m6, winning pairs only ----
    want = {}
    for r in cov_rows:
        if r[idx["best_gold"]] != ".":
            want[(r[idx["seq_id"]], r[idx["best_gold"]])] = []
    for f in iter_m6(p_m6):
        key = (f[0], f[1])
        if key in want:
            ss, se = int(f[9]), int(f[10])
            want[key].append((min(ss, se), max(ss, se)))
    bad_bgc = []
    for r in cov_rows:
        q, b = r[idx["seq_id"]], r[idx["best_gold"]]
        if b == ".":
            if abs(float(r[idx["best_gold_cov"]])) > EPS or int(r[idx["best_gold_len"]]) != 0:
                bad_bgc.append(q)
            continue
        sl = slen.get(b, 0)
        cov = span_bp(want[(q, b)]) / sl if sl else 0.0
        if abs(float(r[idx["best_gold_cov"]]) - cov) > EPS or int(r[idx["best_gold_len"]]) != sl:
            bad_bgc.append(q)
    check("best_gold_cov/best_gold_len agree with the subject-side position-set recomputation", not bad_bgc,
          "%d mismatched" % len(bad_bgc))

    # ---- 7. dom_class / dom_bp / dom_tie, ties awarded to non-LINE ----
    bad_dom = []
    n_tie_re = 0
    for r in cov_rows:
        q = r[idx["seq_id"]]
        per = per_bp.get(q, {})
        if not per:
            if r[idx["dom_class"]] != "." or int(r[idx["dom_bp"]]) != 0:
                bad_dom.append(q)
            continue
        top_bp = max(per.values())
        tied = sorted(c for c, v in per.items() if v == top_bp)
        if len(tied) > 1:
            n_tie_re += 1
        want_c = [c for c in tied if c != TARGET_CLASS] or tied
        if (int(r[idx["dom_bp"]]) != top_bp or r[idx["dom_class"]] != want_c[0]
                or r[idx["dom_tie"]] != ("YES" if len(tied) > 1 else "NO")):
            bad_dom.append(q)
    check("dom_class/dom_bp/dom_tie agree on recomputation (ties awarded to non-%s)" % TARGET_CLASS, not bad_dom,
          "%d mismatched; %d ties on the independent recount" % (len(bad_dom), n_tie_re))

    # ---- 8. gold-standard LINE set non-empty (guard) + five-number summary of lengths ----
    gold_line = [(i, n) for i, n in read_fasta_len(gold) if gold_class(i) == TARGET_CLASS]
    gl = [n for _, n in gold_line]
    n_gold_line = len(gl)
    n_gold_uniq = len(set(i for i, _ in gold_line))
    check("the gold-standard library contains entries of class %s" % TARGET_CLASS, n_gold_line > 0,
          "n=%d" % n_gold_line)
    # gold_side_table.py keys its dict by ID, so a duplicated ID leaves it one row short of the entry count; pick the duplicates out here first
    check("no duplicate IDs among the gold-standard %s entries" % TARGET_CLASS, n_gold_uniq == n_gold_line,
          "(entries %d vs unique IDs %d)" % (n_gold_line, n_gold_uniq))
    if gl:
        q5 = five(gl)
        print("gold-standard %s length (nearest-rank): n=%d min=%d Q25=%d med=%d Q75=%d max=%d mean=%.1f"
              % (TARGET_CLASS, n_gold_line, q5[0], q5[1], q5[2], q5[3], q5[4],
                 sum(gl) / len(gl)))
        if n_gold_line < 50:
            print("WARNING: gold-standard %s entries number only %d; the reference set is thin, down-weight when interpreting."
                  % (TARGET_CLASS, n_gold_line))

    # ---- 9. max_gold_cov / gold_len / gold_len_ratio / n_gold_line_hits ----
    gside_re = {}
    for (q, s), spans in sspans_line.items():
        sl = slen[s]
        cov = span_bp(spans) / sl if sl else 0.0
        a = gside_re.setdefault(q, {"cov": 0.0, "lens": [], "n": 0})
        a["n"] += 1
        if cov > a["cov"]:
            a["cov"] = cov
            a["lens"] = [sl]
        elif cov == a["cov"]:
            a["lens"].append(sl)
    bad_gs, bad_ratio = [], []
    for r in cov_rows:
        q = r[idx["seq_id"]]
        qlen_r = int(r[idx["qlen"]])
        got_cov = float(r[idx["max_gold_cov"]])
        got_len = int(r[idx["gold_len"]])
        got_n = int(r[idx["n_gold_line_hits"]])
        got_ratio = float(r[idx["gold_len_ratio"]])
        a = gside_re.get(q)
        if a is None:
            if got_cov != 0.0 or got_len != 0 or got_n != 0 or got_ratio != 0.0:
                bad_gs.append(q)
            continue
        # the main script takes its max with a strict >, so on a tie the first one encountered wins; here any tied slen is let through
        cands = a["lens"] or [0]
        if abs(got_cov - a["cov"]) > EPS or got_n != a["n"] or got_len not in cands:
            bad_gs.append(q)
            continue
        exp_ratio = qlen_r / got_len if got_len else 0.0
        if abs(got_ratio - exp_ratio) > EPS:
            bad_ratio.append(q)
    check("max_gold_cov/gold_len/n_gold_line_hits agree on independent recomputation", not bad_gs,
          "%d mismatched; with a gold-standard %s hit: %d / without any hit: %d"
          % (len(bad_gs), TARGET_CLASS, len(gside_re), len(cov_rows) - len(gside_re)))
    check("gold_len_ratio == qlen / gold_len", not bad_ratio,
          "%d mismatched" % len(bad_ratio))

    # ---- 10. bucket_strict / bucket_gold recomputed with this script's own implementation of the criteria ----
    def judge(q, qlen_r, gold_cut):
        """A from-scratch rewrite following classify_line.py's assign_strict/assign_gold.

        With gold_cut set to None this is equivalent to assign_strict (no E_truncated branch);
        given a value it is assign_gold -- E ahead of A, the criterion being insufficient gold-side
        coverage. Every input is a quantity recomputed here with the position-set method; none of
        the numeric columns of coverage.tsv are read.
        """
        line_bp = per_bp.get(q, {}).get(TARGET_CLASS, 0)
        line_frac = line_bp / qlen_r
        other_frac = other_re.get(q, 0) / qlen_r
        any_frac = any_re.get(q, 0) / qlen_r
        has_line = line_bp >= cuts["LINE_BP_MIN"] or line_frac >= cuts["LINE_FRAC_CUT"]
        if has_line and line_frac >= cuts["LINE_FRAC_CUT"]:
            gcov = gside_re[q]["cov"] if q in gside_re else 0.0
            if gold_cut is not None and gcov < gold_cut:
                return "E_truncated"
            return "A_true_LINE"
        if has_line and other_frac >= cuts["OTHER_FRAC_CUT"]:
            return "B1_chimeric"
        if has_line:
            return "B2_overextended"
        if any_frac >= cuts["ANY_FRAC_CUT"]:
            return "C_mislabeled"
        return "D_unresolved"

    bad_bs, bad_bg = [], []
    re_cnt = defaultdict(int)
    for r in cov_rows:
        q, qlen_r = r[idx["seq_id"]], int(r[idx["qlen"]])
        if r[idx["bucket_strict"]] != judge(q, qlen_r, None):
            bad_bs.append(q)
        bg = judge(q, qlen_r, cuts["GOLD_COV_CUT"])
        re_cnt[bg] += 1
        if r[idx["bucket_gold"]] != bg:
            bad_bg.append(q)
    check("bucket_strict agrees on recomputation of the criteria", not bad_bs, "%d mismatched" % len(bad_bs))
    check("bucket_gold agrees on recomputation of the criteria (gold_cov_cut=%.2f)" % cuts["GOLD_COV_CUT"],
          not bad_bg, "%d mismatched; independent recomputation %s"
          % (len(bad_bg), {b: re_cnt[b] for b in BUCKETS_GOLD if re_cnt[b]}))

    # ---- 11. hard invariant: an E_truncated row must have bucket_strict == A_true_LINE ----
    e_rows = [r for r in cov_rows if r[idx["bucket_gold"]] == "E_truncated"]
    bad_e = [r[idx["seq_id"]] for r in e_rows if r[idx["bucket_strict"]] != "A_true_LINE"]
    check("every E_truncated row has bucket_strict == A_true_LINE (E is carved out of A)",
          not bad_e, "%d E entries in total, %d violations" % (len(e_rows), len(bad_e)))
    a_gold = sum(1 for r in cov_rows if r[idx["bucket_gold"]] == "A_true_LINE")
    a_strict = sum(1 for r in cov_rows if r[idx["bucket_strict"]] == "A_true_LINE")
    check("the A count under strict == the A + E counts under gold",
          a_strict == a_gold + len(e_rows),
          "(strict A %d vs gold A %d + E %d)" % (a_strict, a_gold, len(e_rows)))

    # ---- 12. gold_side.tsv ----
    if not os.path.exists(p_gs):
        print("Skipping the gold_side.tsv verification: the file does not exist (%s)" % p_gs)
    else:
        g_idx, g_rows = load_tsv(p_gs)
        # this table holds one row per gold-standard LINE and is keyed by ID, so it is compared against the count of unique IDs (duplicate IDs are already reported in item 8)
        check("gold_side.tsv row count == number of gold-standard %s entries" % TARGET_CLASS,
              len(g_rows) == n_gold_uniq,
              "(%d vs unique IDs %d / entries %d)" % (len(g_rows), n_gold_uniq, n_gold_line))
        cov_cols = [c for c in g_idx if "cov_union" in c]
        check("gold_side.tsv carries cov_union columns", bool(cov_cols),
              "found %d columns %s" % (len(cov_cols), cov_cols))
        bad_rng = []
        n_num = 0
        for r in g_rows:
            for c in cov_cols:
                v = r[g_idx[c]]
                if v in (".", "NA", ""):
                    continue
                n_num += 1
                if not 0.0 <= float(v) <= 1.0:
                    bad_rng.append("%s:%s=%s" % (r[0], c, v))
        check("every cov_union column of gold_side.tsv lies within [0,1]", not bad_rng,
              "%d out of range %s (%d values checked in total)" % (len(bad_rng), bad_rng[:5], n_num))

    # ---- 13. the 0.80 threshold of bm_rlb_tier80.tsv really is in force ----
    t_i, t_r = load_tsv(p_t80)
    check("bm_rlb_tier80.tsv row count == query-set entry count", len(t_r) == len(fa),
          "(%d vs %d)" % (len(t_r), len(fa)))
    yes = [r for r in t_r if r[t_i["has_partner"]] == "YES"]
    bad_thr = []
    for r in yes:
        gcov = float(r[t_i["gold_cov"]])
        tcov = float(r[t_i["test_cov"]])
        ident = float(r[t_i["ident"]])
        if gcov + EPS < 0.80 or tcov + EPS < 0.80 or ident + IDENT_EPS < 80.0:
            bad_thr.append(r[t_i["seq_id"]])
    gcovs = [float(r[t_i["gold_cov"]]) for r in yes]
    check("every has_partner=YES row has gold_cov/test_cov >= 0.80 and ident >= 80",
          not bad_thr,
          "%d violations; YES %d / NO %d; gold_cov min %.3f max %.3f (range clamped by the threshold)"
          % (len(bad_thr), len(yes), len(t_r) - len(yes),
             min(gcovs) if gcovs else 0.0, max(gcovs) if gcovs else 0.0))

    print()
    print("Verification finished, %d failed items" % FAIL)
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
