#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Interpretation of the blastn results for the LINE query set. Two bucket assignments reported side by side on one and the same dataset.

Usage: classify_line.py <LINE_vs_gold.m6> <LINE_query.tsv> <gold.fa> <outdir>

★ Why two sets of buckets (the fundamental difference between this script and classify_sine.py)
  The SINE criteria were built for the "too long" failure mode: every ratio there is divided
  by the query's own length (qlen), so the frame of reference is the query, not the gold
  standard. B1_chimeric and B2_overextended both describe "what the extra stretch beyond the
  real element is made of", which presupposes that the query carries surplus flanking sequence.
  The LINE failure mode is the opposite one, "too short / truncated": a 757 bp fragment sits
  100% inside a gold-standard LINE, so line_frac is in fact close to 1.0 and other_frac close
  to 0 -- carrying the criteria over verbatim calls it A_true_LINE at the very first branch, is
  completely blind to truncation, and produces the reversed conclusion that "EDTA/RM2 LINEs are
  all true LINEs".
  Hence this script:
    bucket_strict  the SINE criteria carried over verbatim (only SINE -> LINE), serving as the
                   baseline/control; how blind it is, the measured numbers say for themselves;
    bucket_gold    inserts an E_truncated bucket ahead of A, with the criterion switched to
                   gold-side coverage.
  The two columns are written side by side in coverage.tsv -- same data, same run, so every
  difference comes from the criteria themselves.

★ The raw material for the gold-side frame of reference has been there all along, it was just never written out
  load() has always stored d["s"] (the subject-side intervals) and d["slen"] (the full length
  of the gold-standard entry), but in the SINE version only bm_rlb_tier80() ever used them, and
  there they are pinned down by the 0.80 two-way coverage threshold, so the range of gold_cov
  is clamped to [0.80, 1.00] (measured in zebrafish: min 0.806 / med 1.000). Truncated
  sequences are exactly the ones that threshold discards and records as has_partner=NO.
  This script writes them out as they are, with no threshold, and values as low as 0.05 become
  visible.

Convention 1 (bm_rlb_tier80.tsv): the BM_RLB tier-80 of 2_eval/3_evalC, verbatim the same convention as the SINE version
  HSP intervals merged per (query, subject); ident >= 80%, coverage >= 0.80 on both sides,
  alignment length >= 80 bp; for a given query the highest bitscore wins.
  ★ For LINE this table comes out has_partner=NO on a large scale: the gold-standard median
  length is on the order of 4 kb, and it is physically impossible for a 757 bp fragment to cover
  80% of a gold entry. This is not a bug, it is precisely the point of putting it next to
  convention 2 -- this one measures "is there a corresponding family at all", convention 2
  measures "how much of it is covered".

Convention 2 (coverage.tsv / buckets.tsv): base-level coverage triage
  query side: line_frac = fraction of query bases covered by gold-standard LINEs (the SINE algorithm carried over)
  gold side: max_gold_cov = the largest fraction of any one gold-standard LINE that this query covers (new)
  Only the two together can separate "is this stretch a LINE" from "is this a complete LINE".

★★ bucket_gold / E_truncated / gold_len_ratio are **unusable in Arabidopsis**
  All three take the full length of the gold-standard entry as the denominator, which presupposes
  that the gold standard is a **consensus library**. TAIR10 is a **copy-level annotation**
  (31,189 entries, of which 1,447 are LINEs but with a median of only 302 bp and 67% shorter than
  500 bp); its entries are fragments to begin with. A 1,400 bp EDTA "LINE" can of course cover a
  302 bp gold-standard fragment over its full length -- in Arabidopsis the measured median
  max_gold_cov is close to 1.000 for every source and gold_len_ratio comes out > 1 instead
  (RM2 3.837), leaving the E_truncated bucket nearly empty. **That is not "Arabidopsis has no
  truncation problem", it is that this frame of reference cannot measure it.** summarize.py flags
  gold_side_usable=NO automatically from a data-driven criterion (median gold-standard LINE
  < 500 bp); of the five species only Arabidopsis triggers it. When reading the five-species
  table side by side, do not treat those Arabidopsis columns as a result.
"""
import os
import sys
from collections import defaultdict

TARGET_CLASS = "LINE"

MIN_IDENT = 80.0
MIN_COV = 0.80
MIN_ALN = 80

# ---- Triage constants carried over from the SINE version, not one value altered (used by bucket_strict) ----
# ★ Keeping LINE_BP_MIN at 80 is deliberate: the entire point of bucket_strict is that it is
#   carried over verbatim, and changing this number would stop it from being the baseline.
#   80 bp is only 1.9% of the median gold-standard LINE length (zebrafish 4196 bp), far too
#   permissive for LINEs -- and that is one of the mechanisms by which the carried-over version
#   fails, made visible by the measured counts in buckets.tsv.
LINE_BP_MIN = 80        # absolute threshold for containing genuine LINE material: >= 80 bp covered by gold-standard LINEs
LINE_FRAC_CUT = 0.50    # criterion for "the bulk of it is a true LINE"
OTHER_FRAC_CUT = 0.50   # criterion for "the flank is another known element"
ANY_FRAC_CUT = 0.50     # criterion for "the sequence as a whole is assigned to something in the gold standard"
SENS_CUTS = (0.30, 0.50, 0.70)   # threshold sensitivity

# ---- New: gold-side truncation criterion (used by bucket_gold) ----
# ★ The cutoff is calibrated against the measured distribution, structurally the same move the
#   SINE version made when it settled on 0.50 by "looking for the empirical gap".
#   Calibration uses zebrafish -- the only one of the five species whose reference set is both
#   thick enough and a consensus library (393 gold-standard LINEs, median 4196 bp). Measured
#   quantiles of max_gold_cov (see each species' gold_cov_dist.tsv):
#       control HiTE  Q25 = 0.989   (Dfam Q25 = 1.000, Repbase self-hits are 1.000 by identity)
#       EDTA        Q75 = 0.395   RM2 Q75 = 0.387
#   No samples pile up inside the gap [0.395, 0.989], 0.50 falls within it, and it matches the
#   SINE version's SINE_FRAC_CUT numerically, so the tables of the two pipelines can be read
#   side by side.
#   ★ The conclusion does not hinge on the cutoff: across the three sensitivity levels
#   (0.30/0.50/0.70) the zebrafish E_truncated counts are Repbase 0/0/0, Dfam 0/0/4,
#   HiTE 23/23/27, EDTA 139/181/205, RM2 145/200/221 -- even at the most permissive 0.30 more
#   than half of EDTA/RM2 is still called truncated; the direction does not change.
GOLD_COV_CUT = 0.50
GOLD_SENS_CUTS = (0.30, 0.50, 0.70)

# Thin-reference-set warning line: below this many gold-standard LINEs, D_unresolved cannot be separated from genuine mislabelling
THIN_GOLD_N = 50


def gold_class(sseqid):
    label = sseqid.partition("#")[2]
    cls = label.partition("/")[0]
    return cls if cls else "Unknown"


def count_gold_line(gold_fa):
    """Count the entries of class LINE in the gold-standard library (used by the guard) and collect their length distribution."""
    n_total = 0
    lens = []
    ident = None
    cur = 0
    with open(gold_fa) as fh:
        for line in fh:
            if line.startswith(">"):
                if ident is not None and gold_class(ident) == TARGET_CLASS:
                    lens.append(cur)
                ident = line[1:].split()[0]
                cur = 0
                n_total += 1
            else:
                cur += len(line.strip())
    if ident is not None and gold_class(ident) == TARGET_CLASS:
        lens.append(cur)
    return n_total, lens


def merge_len(spans):
    if not spans:
        return 0
    spans = sorted(spans)
    total = 0
    cs, ce = spans[0]
    for s, e in spans[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            total += ce - cs + 1
            cs, ce = s, e
    return total + ce - cs + 1


def quantiles(vals):
    """Five-number summary, used to calibrate the cutoff. An empty list returns all None."""
    if not vals:
        return (None, None, None, None, None)
    v = sorted(vals)
    n = len(v)

    def q(p):
        i = p * (n - 1)
        lo = int(i)
        hi = min(lo + 1, n - 1)
        return v[lo] + (v[hi] - v[lo]) * (i - lo)

    return (v[0], q(0.25), q(0.50), q(0.75), v[-1])


def load(m6):
    """Aggregate HSPs by (query, subject). Verbatim identical to classify_sine.py's load().

    It also records the length and pident of the **single** highest-bitscore HSP of each pair,
    for use by top_hit(); the summed quantities (nident/length/bits) serve bm_rlb_tier80() only.
    """
    pairs = defaultdict(lambda: {"q": [], "s": [], "nident": 0, "length": 0,
                                 "bits": 0.0, "maxbits": 0.0,
                                 "top_len": 0, "top_ident": 0.0,
                                 "qlen": 0, "slen": 0})
    qspans_by_class = defaultdict(lambda: defaultdict(list))
    qlen = {}
    with open(m6) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 15:
                continue
            q, s = f[0], f[1]
            qs, qe = int(f[7]), int(f[8])
            ss, se = int(f[9]), int(f[10])
            hsp_nident, hsp_len, hsp_bits = int(f[3]), int(f[4]), float(f[12])
            d = pairs[(q, s)]
            d["q"].append((min(qs, qe), max(qs, qe)))
            d["s"].append((min(ss, se), max(ss, se)))
            d["nident"] += hsp_nident
            d["length"] += hsp_len
            d["bits"] += hsp_bits
            if hsp_bits > d["maxbits"]:
                d["maxbits"] = hsp_bits
                d["top_len"] = hsp_len
                d["top_ident"] = 100.0 * hsp_nident / hsp_len if hsp_len else 0.0
            d["qlen"], d["slen"] = int(f[13]), int(f[14])
            qlen[q] = int(f[13])
            qspans_by_class[q][gold_class(s)].append((min(qs, qe), max(qs, qe)))
    return pairs, qspans_by_class, qlen


def bm_rlb_tier80(pairs):
    """★ The summing convention is kept on purpose, verbatim identical to classify_sine.py.

    This has to follow exactly the same convention as the BM_RLB tier-80 of 2_eval/3_evalC, so
    that the hit rate of the present pipeline can be compared side by side with the benchmark
    already in the manuscript; therefore do **not** switch it to a single-HSP convention.
    Triage conclusions always go through the corrected convention of top_hit()/dominant_class()
    and are unaffected by anything here.
    """
    best = {}
    for (q, s), d in pairs.items():
        ident = 100.0 * d["nident"] / d["length"] if d["length"] else 0.0
        tcov = merge_len(d["q"]) / d["qlen"] if d["qlen"] else 0.0
        gcov = merge_len(d["s"]) / d["slen"] if d["slen"] else 0.0
        if ident < MIN_IDENT or d["length"] < MIN_ALN:
            continue
        if tcov < MIN_COV or gcov < MIN_COV:
            continue
        if q not in best or d["bits"] > best[q][1]:
            best[q] = (s, d["bits"], ident, tcov, gcov)
    return best


def top_hit(pairs):
    """The best hit uses the highest bitscore of a single HSP; it must not use the sum over all HSPs of a (q,s) pair.

    ★ Difference from classify_sine.py: the return value grows from 4 fields to 6, the last two
    being the gold-side coverage and the full length of the gold-standard entry for the winning
    pair. The raw material was already sitting in d, the SINE version simply never passed it out.
    """
    best = {}
    for (q, s), d in pairs.items():
        if q not in best or d["maxbits"] > best[q][1]:
            gcov = merge_len(d["s"]) / d["slen"] if d["slen"] else 0.0
            best[q] = (s, d["maxbits"], d["top_ident"], d["top_len"], gcov, d["slen"])
    return best


def gold_side(pairs):
    """★ New: how far each query covers the gold-standard LINE entries (the raw material of the truncation criterion).

    Only pairs whose gold class is LINE are considered, because the question being asked is
    "what fraction of one real LINE does it cover".
    Taking the max instead of the value of the best hit is a deliberately conservative choice:
    as long as it covers **any single** gold-standard LINE to a high degree, it does not count
    as truncated. That direction works against the "truncated" conclusion, which makes the
    conclusion the harder one.

    ★ Tie-breaking rule (made explicit following the precedent of dominant_class, see
      2_check_SINE README §4, item 12):
      on an exact tie in coverage take the candidate with the **largest gold_len**, and if still
      tied the smallest gold_id lexicographically -- **never rely on the line order of the m6**.
      Scope: E_truncated looks only at max_gold_cov, and on a tie all candidates carry the same
      max_gold_cov, so this rule **changes no bucket assignment**; it only guarantees that the
      three columns gold_len / gold_best_line / gold_len_ratio are deterministic. The
      gold_cov_tie column exposes the ties for cross-checking.
    """
    agg = {}
    for (q, s), d in pairs.items():
        if gold_class(s) != TARGET_CLASS:
            continue
        gcov = merge_len(d["s"]) / d["slen"] if d["slen"] else 0.0
        a = agg.setdefault(q, {"max_cov": -1.0, "gold_len": 0, "gold_id": ".",
                               "n_hits": 0, "tie": False})
        a["n_hits"] += 1
        if gcov > a["max_cov"]:
            a["max_cov"] = gcov
            a["gold_len"] = d["slen"]
            a["gold_id"] = s
            a["tie"] = False
        elif gcov == a["max_cov"]:
            # tie: take the largest gold_len; if still tied, the smallest gold_id lexicographically. Independent of line order.
            a["tie"] = True
            if d["slen"] > a["gold_len"] or (d["slen"] == a["gold_len"] and s < a["gold_id"]):
                a["gold_len"] = d["slen"]
                a["gold_id"] = s
    return agg


def dominant_class(spans_by_class):
    """Assign the bulk of the sequence to the class covering the most query bases, independent of the bitscore convention.

    Ties are explicitly awarded to non-LINE (same direction as the SINE version). ★ That
    direction is conservative for the present conclusion: the LINE round sets out to show
    "these are true LINEs but truncated", so handing ties to non-LINE can only weaken the
    "they are LINEs" side; it never argues the conclusion's case for it.
    """
    if not spans_by_class:
        return ".", 0, False
    per = {c: merge_len(sp) for c, sp in spans_by_class.items()}
    top = max(per.values())
    tied = sorted(c for c, v in per.items() if v == top)
    non_target = [c for c in tied if c != TARGET_CLASS]
    return (non_target[0] if non_target else tied[0]), top, len(tied) > 1


def main():
    if len(sys.argv) != 5:
        print("Usage: classify_line.py <LINE_vs_gold.m6> <LINE_query.tsv> <gold.fa> <outdir>")
        sys.exit(2)
    m6, meta_tsv, gold_fa, outdir = sys.argv[1:5]

    # ★ The two reasons for aborting must be reported separately, otherwise run_species.sh will
    #   write "the query set is empty" up as "the gold standard has no LINE" and the log text
    #   will not match the real cause (with a query set of 0 the upstream step skipped blastn, so
    #   the m6 does not exist at all and running on would merely raise a FileNotFoundError traceback).
    if not os.path.exists(m6):
        print("ERROR: cannot find %s" % m6)
        print("      most likely the query set of this species is empty (the merged library holds no sequence of class %s),"
              % TARGET_CLASS)
        print("      so the upstream run_species.sh skipped blastn. That is a different thing from 'the gold standard has no %s';"
              % TARGET_CLASS)
        print("      do not conflate the two. Aborted, no results produced.")
        sys.exit(1)

    n_gold, gold_lens = count_gold_line(gold_fa)
    n_gold_line = len(gold_lens)
    gq = quantiles(gold_lens)
    print("Gold-standard library: %d entries, of which class %s: %d" % (n_gold, TARGET_CLASS, n_gold_line))
    if n_gold_line == 0:
        print("ERROR: the gold-standard library holds no entry of class %s, so the triage criteria of this pipeline do not hold." % TARGET_CLASS)
        print("      Running on would call every query sequence C_mislabeled, when the real reason is only that the gold")
        print("      standard has no %s category at all. Aborted, no results produced." % TARGET_CLASS)
        sys.exit(1)
    print("  gold-standard %s length: min %d / Q25 %.0f / med %.0f / Q75 %.0f / max %d"
          % (TARGET_CLASS, gq[0], gq[1], gq[2], gq[3], gq[4]))
    if n_gold_line < THIN_GOLD_N:
        print("  WARNING: gold-standard %s entries number only %d (< %d); the reference set is thin."
              % (TARGET_CLASS, n_gold_line, THIN_GOLD_N))
        print("        D_unresolved and genuine mislabelling cannot be separated in this species; down-weight when interpreting.")

    os.makedirs(outdir, exist_ok=True)

    meta = {}
    with open(meta_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            meta[f[0]] = {"source": f[1], "tag": f[2], "super": f[4], "length": int(f[5])}

    pairs, qspans, qlen_hit = load(m6)
    best80 = bm_rlb_tier80(pairs)
    best_any = top_hit(pairs)
    gside = gold_side(pairs)

    with open(os.path.join(outdir, "bm_rlb_tier80.tsv"), "w") as fh:
        fh.write("seq_id\tsource\tdiag_tag\tqlen\thas_partner\tgold_id\tgold_class\tident\ttest_cov\tgold_cov\n")
        for sid in sorted(meta, key=lambda x: (meta[x]["source"], -meta[x]["length"])):
            if sid in best80:
                s, _, ident, tcov, gcov = best80[sid]
                fh.write("%s\t%s\t%s\t%d\tYES\t%s\t%s\t%.1f\t%.3f\t%.3f\n" % (
                    sid, meta[sid]["source"], meta[sid]["tag"], meta[sid]["length"],
                    s, gold_class(s), ident, tcov, gcov))
            else:
                fh.write("%s\t%s\t%s\t%d\tNO\t.\t.\t.\t.\t.\n" % (
                    sid, meta[sid]["source"], meta[sid]["tag"], meta[sid]["length"]))

    # ★ One class more than the SINE version, Retroposon: it stands as a class of its own under
    #   this taxonomy (26 entries in rice / 5 in zebrafish / 3 in Arabidopsis) and, like LINE, is a
    #   non-LTR retroelement; leaving it out would silently forfeit traceability.
    #   This column only feeds the bp_ output and enters no criterion, so it does not affect the
    #   "carried over verbatim" character of bucket_strict.
    classes = ["LINE", "SINE", "LTR", "DNA", "RC", "PLE", "Retroposon",
               "Satellite", "tRNA", "Unknown"]
    cov_rows = []
    n_tie = 0
    for sid in meta:
        qlen = meta[sid]["length"]
        per = {c: merge_len(qspans[sid].get(c, [])) for c in classes}
        other_spans = []
        for c, spans in qspans[sid].items():
            if c != TARGET_CLASS:
                other_spans.extend(spans)
        other_bp = merge_len(other_spans)
        all_spans = [sp for spans in qspans[sid].values() for sp in spans]
        any_bp = merge_len(all_spans)
        bh = best_any.get(sid)
        gs = gside.get(sid)
        dom_c, dom_bp, dom_tie = dominant_class(qspans[sid])
        if dom_tie:
            n_tie += 1
        cov_rows.append({
            "dom_class": dom_c, "dom_bp": dom_bp, "dom_tie": "YES" if dom_tie else "NO",
            "seq_id": sid, "source": meta[sid]["source"], "tag": meta[sid]["tag"],
            "super": meta[sid]["super"], "qlen": qlen,
            "line_bp": per[TARGET_CLASS], "other_bp": other_bp, "any_bp": any_bp,
            "per": per,
            "best_id": bh[0] if bh else ".",
            "best_class": gold_class(bh[0]) if bh else ".",
            "best_ident": bh[2] if bh else 0.0,
            "best_aln": bh[3] if bh else 0,
            "best_gold_cov": bh[4] if bh else 0.0,
            "best_gold_len": bh[5] if bh else 0,
            "max_gold_cov": gs["max_cov"] if gs else 0.0,
            "gold_len": gs["gold_len"] if gs else 0,
            "gold_best_line": gs["gold_id"] if gs else ".",
            "n_gold_line_hits": gs["n_hits"] if gs else 0,
            "gold_cov_tie": "YES" if (gs and gs["tie"]) else "NO",
        })

    def assign_strict(r, cut):
        """★ classify_sine.py's assign() carried over verbatim, with sine swapped for line.

        Structurally blind to truncation: a truncated fragment has line_frac close to 1.0 ->
        the first branch already calls it A. It is kept so that "carrying the criteria over makes
        them fail" is said by the measured counts themselves rather than merely asserted.
        """
        line_frac = r["line_bp"] / r["qlen"]
        other_frac = r["other_bp"] / r["qlen"]
        any_frac = r["any_bp"] / r["qlen"]
        has_line = r["line_bp"] >= LINE_BP_MIN or line_frac >= cut
        if has_line and line_frac >= cut:
            return "A_true_LINE"
        if has_line and other_frac >= OTHER_FRAC_CUT:
            return "B1_chimeric"
        if has_line:
            return "B2_overextended"
        if any_frac >= ANY_FRAC_CUT:
            return "C_mislabeled"
        return "D_unresolved"

    def assign_gold(r, cut, gold_cut):
        """★ Extended version: E_truncated is inserted ahead of A, every other branch is verbatim identical to assign_strict.

        Inserting it ahead of A is mandatory -- a truncated fragment has line_frac close to 1.0,
        so placed after A it would never be reachable (measured evidence in README, criteria section).
        """
        line_frac = r["line_bp"] / r["qlen"]
        other_frac = r["other_bp"] / r["qlen"]
        any_frac = r["any_bp"] / r["qlen"]
        has_line = r["line_bp"] >= LINE_BP_MIN or line_frac >= cut
        if has_line and line_frac >= cut and r["max_gold_cov"] < gold_cut:
            return "E_truncated"
        if has_line and line_frac >= cut:
            return "A_true_LINE"
        if has_line and other_frac >= OTHER_FRAC_CUT:
            return "B1_chimeric"
        if has_line:
            return "B2_overextended"
        if any_frac >= ANY_FRAC_CUT:
            return "C_mislabeled"
        return "D_unresolved"

    for r in cov_rows:
        r["bucket_strict"] = assign_strict(r, LINE_FRAC_CUT)
        r["bucket_gold"] = assign_gold(r, LINE_FRAC_CUT, GOLD_COV_CUT)

    with open(os.path.join(outdir, "coverage.tsv"), "w") as fh:
        fh.write("seq_id\tsource\tdiag_tag\tsuperfamily\tqlen\tline_bp\tline_frac\t"
                 "other_bp\tother_frac\tany_bp\tany_frac\t"
                 + "\t".join("bp_" + c for c in classes)
                 + "\tdom_class\tdom_bp\tdom_tie\tbest_gold\tbest_class\tbest_ident\tbest_aln"
                 + "\tbest_gold_cov\tbest_gold_len"
                 + "\tgold_best_line\tgold_len\tmax_gold_cov\tgold_len_ratio\tn_gold_line_hits"
                 + "\tgold_cov_tie\tbucket_strict\tbucket_gold\n")
        for r in sorted(cov_rows, key=lambda x: (x["source"], -x["qlen"])):
            ratio = r["qlen"] / r["gold_len"] if r["gold_len"] else 0.0
            fh.write("%s\t%s\t%s\t%s\t%d\t%d\t%.3f\t%d\t%.3f\t%d\t%.3f\t%s\t%s\t%d\t%s\t%s\t%s\t%.1f\t%d\t"
                     "%.3f\t%d\t%s\t%d\t%.3f\t%.3f\t%d\t%s\t%s\t%s\n" % (
                         r["seq_id"], r["source"], r["tag"], r["super"], r["qlen"],
                         r["line_bp"], r["line_bp"] / r["qlen"],
                         r["other_bp"], r["other_bp"] / r["qlen"],
                         r["any_bp"], r["any_bp"] / r["qlen"],
                         "\t".join(str(r["per"][c]) for c in classes),
                         r["dom_class"], r["dom_bp"], r["dom_tie"],
                         r["best_id"], r["best_class"], r["best_ident"], r["best_aln"],
                         r["best_gold_cov"], r["best_gold_len"],
                         r["gold_best_line"], r["gold_len"], r["max_gold_cov"], ratio,
                         r["n_gold_line_hits"], r["gold_cov_tie"],
                         r["bucket_strict"], r["bucket_gold"]))

    buckets_strict = ["A_true_LINE", "B1_chimeric", "B2_overextended",
                      "C_mislabeled", "D_unresolved"]
    buckets_gold = ["A_true_LINE", "E_truncated", "B1_chimeric", "B2_overextended",
                    "C_mislabeled", "D_unresolved"]
    order = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]

    # ★ The per-bucket base counts bp_<bucket> line up with the SINE version's buckets.tsv:
    #   without them this table alone cannot reproduce the kind of "where the bases went"
    #   decomposition of 2_check_SINE README §3.1, and one would have to go back to
    #   coverage.tsv and recompute.
    with open(os.path.join(outdir, "buckets.tsv"), "w") as fh:
        fh.write("judgement\tsource\tn_total\tbp_total\t"
                 + "\t".join("n_" + b for b in buckets_gold) + "\t"
                 + "\t".join("bp_" + b for b in buckets_gold) + "\n")
        for key, blist in (("strict", buckets_strict), ("gold", buckets_gold)):
            counts = defaultdict(lambda: defaultdict(int))
            bpb = defaultdict(lambda: defaultdict(int))
            bps = defaultdict(int)
            for r in cov_rows:
                counts[r["source"]][r["bucket_" + key]] += 1
                bpb[r["source"]][r["bucket_" + key]] += r["qlen"]
                bps[r["source"]] += r["qlen"]
            for src in order:
                if src not in counts:
                    continue
                fh.write("%s\t%s\t%d\t%d\t%s\t%s\n" % (
                    key, src, sum(counts[src].values()), bps[src],
                    "\t".join(str(counts[src][b]) for b in buckets_gold),
                    "\t".join(str(bpb[src][b]) for b in buckets_gold)))

    # ★ The table backing the calibration of GOLD_COV_CUT: the same "look for the empirical gap"
    #   approach the SINE version used when it settled on 0.50.
    with open(os.path.join(outdir, "gold_cov_dist.tsv"), "w") as fh:
        fh.write("source\tn\tn_with_line_hit\tmin\tq25\tmed\tq75\tmax\t"
                 "median_qlen\tmedian_gold_len\tmedian_len_ratio\n")
        for src in order:
            rows = [r for r in cov_rows if r["source"] == src]
            if not rows:
                continue
            hit = [r for r in rows if r["n_gold_line_hits"] > 0]
            qs = quantiles([r["max_gold_cov"] for r in hit])
            mq = quantiles([r["qlen"] for r in rows])
            mg = quantiles([r["gold_len"] for r in hit])
            mr = quantiles([r["qlen"] / r["gold_len"] for r in hit if r["gold_len"]])
            fh.write("%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%.0f\t%s\t%s\n" % (
                src, len(rows), len(hit),
                "%.3f" % qs[0] if qs[0] is not None else "NA",
                "%.3f" % qs[1] if qs[1] is not None else "NA",
                "%.3f" % qs[2] if qs[2] is not None else "NA",
                "%.3f" % qs[3] if qs[3] is not None else "NA",
                "%.3f" % qs[4] if qs[4] is not None else "NA",
                mq[2],
                "%.0f" % mg[2] if mg[2] is not None else "NA",
                "%.3f" % mr[2] if mr[2] is not None else "NA"))

    with open(os.path.join(outdir, "threshold_sensitivity.tsv"), "w") as fh:
        fh.write("judgement\tcut\tsource\t" + "\t".join("n_" + b for b in buckets_gold) + "\n")
        for cut in SENS_CUTS:
            c2 = defaultdict(lambda: defaultdict(int))
            for r in cov_rows:
                c2[r["source"]][assign_strict(r, cut)] += 1
            for src in order:
                if src in c2:
                    fh.write("strict_line_frac\t%.2f\t%s\t%s\n" % (
                        cut, src, "\t".join(str(c2[src][b]) for b in buckets_gold)))
        for gcut in GOLD_SENS_CUTS:
            c2 = defaultdict(lambda: defaultdict(int))
            for r in cov_rows:
                c2[r["source"]][assign_gold(r, LINE_FRAC_CUT, gcut)] += 1
            for src in order:
                if src in c2:
                    fh.write("gold_cov\t%.2f\t%s\t%s\n" % (
                        gcut, src, "\t".join(str(c2[src][b]) for b in buckets_gold)))

    # ★ Sources outside `order` (extract_line.py records source="NA" for entries whose prefix does
    #   not match) do get into coverage.tsv but not into buckets / gold_cov_dist /
    #   threshold_sensitivity, and are silently undercounted there. Measured as 0 entries in all
    #   five species, but "it happened not to occur" is no guarantee.
    off = sorted({r["source"] for r in cov_rows} - set(order))
    if off:
        n_off = sum(1 for r in cov_rows if r["source"] in off)
        print("WARNING: %d sequences have a source outside %s (%s)."
              % (n_off, "/".join(order), "/".join(off)))
        print("      They do have rows in coverage.tsv, but do not enter buckets.tsv / gold_cov_dist.tsv"
              " / threshold_sensitivity.tsv,")
        print("      so the totals of those three tables come out %d entries short of the query set. Check the header prefixes first." % n_off)

    n80 = sum(1 for s in meta if s in best80)
    over = [r["best_aln"] / r["qlen"] for r in cov_rows if r["best_aln"] > r["qlen"]]
    print("OK: %d queries" % len(meta))
    print("  with a corresponding family under BM_RLB tier-80: %d" % n80)
    print("  with a tie in dom_class: %d (ties are always awarded to non-%s)" % (n_tie, TARGET_CLASS))
    print("  with best_aln > qlen: %d, largest ratio %.3f (should only be the slight excess caused by gap columns)"
          % (len(over), max(over) if over else 1.0))
    print("  triage (strict = SINE criteria carried over):")
    cs = defaultdict(lambda: defaultdict(int))
    cg = defaultdict(lambda: defaultdict(int))
    for r in cov_rows:
        cs[r["source"]][r["bucket_strict"]] += 1
        cg[r["source"]][r["bucket_gold"]] += 1
    for src in order:
        if src in cs:
            print("    %-8s %s" % (src, dict(cs[src])))
    print("  triage (gold = with E_truncated added, gold_cov_cut=%.2f):" % GOLD_COV_CUT)
    for src in order:
        if src in cg:
            print("    %-8s %s" % (src, dict(cg[src])))


if __name__ == "__main__":
    main()
