#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Two parallel readings of the blastn results for the SINE query set.

Usage: classify_sine.py <SINE_vs_gold.m6> <SINE_query.tsv> <gold.fa> <outdir>

<gold.fa> is the gold standard library itself, used for one thing only: counting how many entries
of class SINE it contains. This step is a guard, not an option -- when the gold standard contains
0 SINE entries (as is the case for maize and fruit fly), every query sequence would be called
C_mislabeled, but the real reason is simply that the gold standard has no SINE category at all,
not that the query sequences are mislabeled. So when the SINE count is 0 the script aborts with an
error and produces no results.

Convention one (bm_rlb_tier80.tsv): the BM_RLB tier-80 of 2_eval/3_evalC
  HSP intervals merged per (query, subject); ident >= 80%, coverage >= 0.80 on both sides,
  alignment length >= 80 bp; for each query the hit with the highest bitscore is taken.

Convention two (coverage.tsv / buckets.tsv): base-level coverage triage
  For each query, the gold standard entries that hit it are grouped by class and the query-side
  intervals are merged within each group, giving how many bases of that query are covered by
  "true SINE" and how many by some other class.
  The main criterion is sine_frac = the fraction of query bases covered by gold standard SINE.
  The cutoff of 0.50 is taken from a gap in the observed distribution: Q25 of the control group
  (Repbase/Dfam/HiTE) is 0.836 and Q75 of EDTA/RM2 is 0.210, with no sample in between.
  buckets.tsv comes with a threshold sensitivity table.

* 2026-08-17, aligned with 5_check_LINE: a gold-side frame of reference was added, producing two
  bucket assignments side by side.
  The original version had only the query-side frame of reference: every ratio had qlen (the length
  of the query itself) as its denominator, and the question asked was "how much of this query is
  true SINE". That is sensitive to overextension (B1_chimeric / B2_overextended both describe the
  extra stretch a query carries), but structurally blind to being too short / truncated -- a fragment
  covering only one third of a gold standard SINE still has a sine_frac close to 1.0 and is called
  A_true_SINE by the very first branch.

  The gold-side raw material was there all along: load() stores d["s"] (subject-side intervals) and
  d["slen"] (full length of the gold standard entry), but in the original version only bm_rlb_tier80()
  ever used them, and there they were pinned by the 0.80 two-sided coverage threshold, so gold_cov
  was clamped to [0.80, 1.00] -- precisely the truncated sequences being the ones the threshold threw
  out and wrote as has_partner=NO. This version emits it as it is, with no threshold.

  So two bucket assignments are produced side by side from the same data:
    bucket_strict  the five-bucket criteria, character-for-character as before the change, serving as
                   baseline / control (= the value of the original bucket column)
    bucket_gold    inserts one E_truncated bucket ahead of A, with the criterion switched to gold-side coverage
  The two columns sit side by side in coverage.tsv, so every difference comes from the criteria themselves.
  * Not one existing column was deleted, renamed or moved; all new columns are appended at the end
    (including the retained bucket column), so old downstream scripts reading coverage.tsv are
    unaffected. buckets.tsv / threshold_sensitivity.tsv, on the other hand, were made isomorphic to
    the LINE version (one extra judgement column), so downstream scripts reading those two tables
    need to be updated in step.

* Precondition for the gold-side frame of reference: the gold standard must be a **consensus library**
  If the gold standard is a copy-level annotation (its entries are fragments themselves), max_gold_cov
  will be close to 1.0 across the board and the E_truncated bucket will be nearly empty -- which does
  not mean "there is no truncation problem", it means this frame of reference cannot measure it.
  Before interpreting the five-species table, look first at the length distribution of that species'
  gold standard SINEs.
"""
import os
import sys
from collections import defaultdict

MIN_IDENT = 80.0
MIN_COV = 0.80
MIN_ALN = 80

SINE_BP_MIN = 80        # absolute threshold for containing a true SINE component: >= 80 bp covered by gold standard SINE
SINE_FRAC_CUT = 0.50    # criterion for the body being a true SINE
OTHER_FRAC_CUT = 0.50   # criterion for the flank being another known element
ANY_FRAC_CUT = 0.50     # criterion for the sequence as a whole having an assignment in the gold standard
SENS_CUTS = (0.30, 0.50, 0.70)   # threshold sensitivity

# ---- new: gold-side truncation criterion (used by bucket_gold) ----
# * Set to the same value 0.50 as GOLD_COV_CUT in 5_check_LINE/0_bin/classify_line.py, and also
#   consistent with SINE_FRAC_CUT in this file, so the tables of the two pipelines can be read side by side.
#   Not raising the cutoff to 0.80 is deliberate: 0.80 would coincide with MIN_COV of bm_rlb_tier80,
#   which would merge two separate questions -- "is there a corresponding family at all" and
#   "how much of it is covered" -- into one.
GOLD_COV_CUT = 0.50
GOLD_SENS_CUTS = (0.30, 0.50, 0.70)   # gold-side threshold sensitivity


def gold_class(sseqid):
    label = sseqid.partition("#")[2]
    cls = label.partition("/")[0]
    return cls if cls else "Unknown"


def count_gold_sine(gold_fa):
    """Count the entries of class SINE in the gold standard library (for the guard)."""
    n_total = 0
    n_sine = 0
    with open(gold_fa) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            n_total += 1
            if gold_class(line[1:].split()[0]) == "SINE":
                n_sine += 1
    return n_total, n_sine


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
    """Five-number summary, used to calibrate the cutoff. An empty list returns all None.
    Character-for-character identical to classify_line.py."""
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
    """Aggregate HSPs per (query, subject).

    Also records the length and pident of the **single** HSP with the highest bitscore within that
    pairing, for use by top_hit(); the summed quantities (nident/length/bits) are only for
    bm_rlb_tier80().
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
    """* The summing convention is retained deliberately (both ident and bitscore are summed over all
    HSPs of a (q,s) pair).

    This has to follow exactly the same convention as the BM_RLB tier-80 of 2_eval/3_evalC, so that the
    hit rate of this pipeline can be compared side by side with the benchmarks already in the manuscript;
    therefore do **not** switch it to a single-HSP convention.
    Triage conclusions always go through the corrected convention of top_hit()/dominant_class() and are
    unaffected by what happens here.
    One difference in convention from evalC remains: the WHITELIST of evalC does not include Satellite
    and therefore drops pairings with gold class = Satellite, whereas this function does not drop them
    (2 entries are involved in zebrafish).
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
    """The best hit uses the highest bitscore of a single HSP; it must not use the sum over all HSPs
    of a (q,s) pair.

    Summing makes subjects that are "long and contain internal multi-copies" win systematically: one
    stretch of query hitting two copies inside a subject gets scored twice, producing the absurd result
    best_aln > qlen. In practice, under the summing convention 8 of 18 gold standard SINEs fail to
    recognise themselves.
    The reported best_aln / best_ident must likewise be the length and pident **of the winning HSP
    itself**, otherwise they remain products of summing: before the change, 65 of the 148 rows with a
    hit had best_aln > qlen, with a maximum ratio of 5.79; after the change only 36 slightly exceed it
    (maximum 1.13), which is the alignment column count including query-side gap columns, and is normal.

    * 2026-08-17: the return value was extended from 4 items to 6; the last two are the gold-side
    coverage of the winning pairing and the full length of the gold standard entry. The raw material was
    already in d, the original version simply did not pass it out. The way the winner is chosen is
    unchanged, so the first 4 items are character-for-character identical to before the change.
    """
    best = {}
    for (q, s), d in pairs.items():
        if q not in best or d["maxbits"] > best[q][1]:
            gcov = merge_len(d["s"]) / d["slen"] if d["slen"] else 0.0
            best[q] = (s, d["maxbits"], d["top_ident"], d["top_len"], gcov, d["slen"])
    return best


def gold_side(pairs):
    """* New: how much of each gold standard SINE entry a given query covers (raw material for the
    truncation criterion).

    Only pairings with gold class SINE are considered, because the question is "what fraction of a true
    SINE does it cover". Taking the max rather than the value of the best hit is a deliberately
    conservative choice: as long as it covers **any one** gold standard SINE to a high degree, it does
    not count as truncated. That direction works against the conclusion "truncated", which makes the
    conclusion harder.

    * Tie-breaking rule (made explicit, following the precedent of dominant_class):
      when coverages tie exactly, the entry with the **largest gold_len** is taken; if still tied, the
      lexicographically smallest gold_id. It does **not** depend on the row order of the m6 file.
      Scope: E_truncated looks only at max_gold_cov, and in a tie the candidates all have the same
      max_gold_cov value, so this rule **changes no bucket assignment at all**; it only guarantees that
      the three columns gold_len / gold_best_sine / gold_len_ratio are deterministic. The gold_cov_tie
      column exposes ties for checking.
    """
    agg = {}
    for (q, s), d in pairs.items():
        if gold_class(s) != "SINE":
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
            # Tie: take the largest gold_len; if still tied, the lexicographically smallest gold_id. Independent of row order.
            a["tie"] = True
            if d["slen"] > a["gold_len"] or (d["slen"] == a["gold_len"] and s < a["gold_id"]):
                a["gold_len"] = d["slen"]
                a["gold_id"] = s
    return agg


def dominant_class(spans_by_class):
    """Assign the body of the sequence to the class covering the most query bases, independent of the
    bitscore convention.

    Ties are explicitly awarded to non-SINE (the conservative direction): SINE is called only when the
    maximum is unique and belongs to SINE, so that a "joint first place" cannot quietly become SINE
    through dictionary insertion order. The third return value flags whether a tie occurred.
    """
    if not spans_by_class:
        return ".", 0, False
    per = {c: merge_len(sp) for c, sp in spans_by_class.items()}
    top = max(per.values())
    tied = sorted(c for c, v in per.items() if v == top)
    non_sine = [c for c in tied if c != "SINE"]
    return (non_sine[0] if non_sine else tied[0]), top, len(tied) > 1


def main():
    if len(sys.argv) != 5:
        print("Usage: classify_sine.py <SINE_vs_gold.m6> <SINE_query.tsv> <gold.fa> <outdir>")
        sys.exit(2)
    m6, meta_tsv, gold_fa, outdir = sys.argv[1:5]

    n_gold, n_gold_sine = count_gold_sine(gold_fa)
    print("Gold standard library: %d entries, of which %d are of class SINE" % (n_gold, n_gold_sine))
    if n_gold_sine == 0:
        print("Error: the gold standard library contains no entry of class SINE, so the triage criteria of this pipeline do not hold.")
        print("       Running anyway would call every query sequence C_mislabeled, when the real reason is simply that the")
        print("       gold standard has no SINE category (the maize and fruit fly gold standard libraries have 0). Aborted, no results produced.")
        sys.exit(1)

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

    classes = ["SINE", "LINE", "LTR", "DNA", "RC", "PLE", "Satellite", "tRNA", "Unknown"]
    cov_rows = []
    n_tie = 0
    for sid in meta:
        qlen = meta[sid]["length"]
        per = {c: merge_len(qspans[sid].get(c, [])) for c in classes}
        other_spans = []
        for c, spans in qspans[sid].items():
            if c != "SINE":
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
            "sine_bp": per["SINE"], "other_bp": other_bp, "any_bp": any_bp,
            "per": per,
            "best_id": bh[0] if bh else ".",
            "best_class": gold_class(bh[0]) if bh else ".",
            "best_ident": bh[2] if bh else 0.0,
            "best_aln": bh[3] if bh else 0,
            "best_gold_cov": bh[4] if bh else 0.0,
            "best_gold_len": bh[5] if bh else 0,
            "max_gold_cov": gs["max_cov"] if gs else 0.0,
            "gold_len": gs["gold_len"] if gs else 0,
            "gold_best_sine": gs["gold_id"] if gs else ".",
            "n_gold_sine_hits": gs["n_hits"] if gs else 0,
            "gold_cov_tie": "YES" if (gs and gs["tie"]) else "NO",
        })

    def assign_strict(r, cut):
        """Character-for-character identical to the pre-change assign(), not one character touched
        (only the function name was changed).

        It is the baseline / control: the values of the bucket_strict column must match the pre-change
        bucket column exactly, and any difference means something was broken.
        """
        sine_frac = r["sine_bp"] / r["qlen"]
        other_frac = r["other_bp"] / r["qlen"]
        any_frac = r["any_bp"] / r["qlen"]
        # Two independent thresholds: an absolute one (>= 80 bp, which blocks scattered hits on long sequences) or a relative one (>= the cutoff).
        # The old formulation floor = min(80, 0.5*qlen) degenerates to sine_bp >= 0.5*qlen when qlen < 160,
        # i.e. sine_frac >= 0.50; identical to the criterion for bucket A (cut = 0.50), so buckets B1/B2 were
        # unreachable for sequences with qlen < 160 -- short sequences could only land in A/C/D.
        has_sine = r["sine_bp"] >= SINE_BP_MIN or sine_frac >= cut
        if has_sine and sine_frac >= cut:
            return "A_true_SINE"
        if has_sine and other_frac >= OTHER_FRAC_CUT:
            return "B1_chimeric"
        if has_sine:
            return "B2_overextended"
        if any_frac >= ANY_FRAC_CUT:
            return "C_mislabeled"
        return "D_unresolved"

    def assign_gold(r, cut, gold_cut):
        """* Extended version: E_truncated is inserted ahead of A, all other branches being
        character-for-character identical to assign_strict.

        Inserting it ahead of A is mandatory -- a truncated fragment has a sine_frac close to 1.0, and
        placed after A it would never be reachable.
        """
        sine_frac = r["sine_bp"] / r["qlen"]
        other_frac = r["other_bp"] / r["qlen"]
        any_frac = r["any_bp"] / r["qlen"]
        has_sine = r["sine_bp"] >= SINE_BP_MIN or sine_frac >= cut
        if has_sine and sine_frac >= cut and r["max_gold_cov"] < gold_cut:
            return "E_truncated"
        if has_sine and sine_frac >= cut:
            return "A_true_SINE"
        if has_sine and other_frac >= OTHER_FRAC_CUT:
            return "B1_chimeric"
        if has_sine:
            return "B2_overextended"
        if any_frac >= ANY_FRAC_CUT:
            return "C_mislabeled"
        return "D_unresolved"

    for r in cov_rows:
        r["bucket_strict"] = assign_strict(r, SINE_FRAC_CUT)
        # * The old column name bucket is retained, its value identically equal to bucket_strict, so old downstream scripts can keep reading it.
        r["bucket"] = r["bucket_strict"]
        r["bucket_gold"] = assign_gold(r, SINE_FRAC_CUT, GOLD_COV_CUT)

    # * Column order convention: the first 28 columns (up to and including bucket) are character-for-character
    #   identical to before the change -- no column deleted, renamed or moved; the 10 new columns are all appended
    #   after bucket, so old downstream scripts taking values by column name are unaffected.
    #   This is also the only difference in column layout between this file and classify_line.py (the LINE version
    #   carries no historical baggage: it ends directly with bucket_strict / bucket_gold and has one extra
    #   bp_Retroposon column).
    with open(os.path.join(outdir, "coverage.tsv"), "w") as fh:
        fh.write("seq_id\tsource\tdiag_tag\tsuperfamily\tqlen\tsine_bp\tsine_frac\t"
                 "other_bp\tother_frac\tany_bp\tany_frac\t"
                 + "\t".join("bp_" + c for c in classes)
                 + "\tdom_class\tdom_bp\tdom_tie\tbest_gold\tbest_class\tbest_ident\tbest_aln\tbucket"
                 + "\tbest_gold_cov\tbest_gold_len"
                 + "\tgold_best_sine\tgold_len\tmax_gold_cov\tgold_len_ratio\tn_gold_sine_hits"
                 + "\tgold_cov_tie\tbucket_strict\tbucket_gold\n")
        for r in sorted(cov_rows, key=lambda x: (x["source"], -x["qlen"])):
            ratio = r["qlen"] / r["gold_len"] if r["gold_len"] else 0.0
            fh.write("%s\t%s\t%s\t%s\t%d\t%d\t%.3f\t%d\t%.3f\t%d\t%.3f\t%s\t%s\t%d\t%s\t%s\t%s\t%.1f\t%d\t%s\t"
                     "%.3f\t%d\t%s\t%d\t%.3f\t%.3f\t%d\t%s\t%s\t%s\n" % (
                         r["seq_id"], r["source"], r["tag"], r["super"], r["qlen"],
                         r["sine_bp"], r["sine_bp"] / r["qlen"],
                         r["other_bp"], r["other_bp"] / r["qlen"],
                         r["any_bp"], r["any_bp"] / r["qlen"],
                         "\t".join(str(r["per"][c]) for c in classes),
                         r["dom_class"], r["dom_bp"], r["dom_tie"],
                         r["best_id"], r["best_class"], r["best_ident"], r["best_aln"],
                         r["bucket"],
                         r["best_gold_cov"], r["best_gold_len"],
                         r["gold_best_sine"], r["gold_len"], r["max_gold_cov"], ratio,
                         r["n_gold_sine_hits"], r["gold_cov_tie"],
                         r["bucket_strict"], r["bucket_gold"]))

    buckets_strict = ["A_true_SINE", "B1_chimeric", "B2_overextended",
                      "C_mislabeled", "D_unresolved"]
    buckets_gold = ["A_true_SINE", "E_truncated", "B1_chimeric", "B2_overextended",
                    "C_mislabeled", "D_unresolved"]
    order = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]

    # * Isomorphic to buckets.tsv of classify_line.py: the first column judgement splits the table into a
    #   strict block and a gold block, the two sharing the six-bucket header (E_truncated is identically 0 in
    #   the strict block; the column is kept so the two blocks can be read in alignment).
    #   Note: this is incompatible with the pre-change buckets.tsv (one extra leading column), so downstream
    #   scripts reading it need to be updated in step.
    with open(os.path.join(outdir, "buckets.tsv"), "w") as fh:
        fh.write("judgement\tsource\tn_total\tbp_total\t"
                 + "\t".join("n_" + b for b in buckets_gold) + "\t"
                 + "\t".join("bp_" + b for b in buckets_gold) + "\n")
        for key, _blist in (("strict", buckets_strict), ("gold", buckets_gold)):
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

    # * The table underpinning the calibration of GOLD_COV_CUT, following the same "look for a gap in the observed distribution" approach used to set SINE_FRAC_CUT=0.50.
    with open(os.path.join(outdir, "gold_cov_dist.tsv"), "w") as fh:
        fh.write("source\tn\tn_with_sine_hit\tmin\tq25\tmed\tq75\tmax\t"
                 "median_qlen\tmedian_gold_len\tmedian_len_ratio\n")
        for src in order:
            rows = [r for r in cov_rows if r["source"] == src]
            if not rows:
                continue
            hit = [r for r in rows if r["n_gold_sine_hits"] > 0]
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
                    fh.write("strict_sine_frac\t%.2f\t%s\t%s\n" % (
                        cut, src, "\t".join(str(c2[src][b]) for b in buckets_gold)))
        for gcut in GOLD_SENS_CUTS:
            c2 = defaultdict(lambda: defaultdict(int))
            for r in cov_rows:
                c2[r["source"]][assign_gold(r, SINE_FRAC_CUT, gcut)] += 1
            for src in order:
                if src in c2:
                    fh.write("gold_cov\t%.2f\t%s\t%s\n" % (
                        gcut, src, "\t".join(str(c2[src][b]) for b in buckets_gold)))

    n80 = sum(1 for s in meta if s in best80)
    over = [r["best_aln"] / r["qlen"] for r in cov_rows if r["best_aln"] > r["qlen"]]
    print("OK: %d queries" % len(meta))
    print("  with a corresponding family under BM_RLB tier-80: %d" % n80)
    print("  with a tie in dom_class: %d (ties are always awarded to non-SINE)" % n_tie)
    print("  with best_aln > qlen: %d, maximum ratio %.3f (should only be the slight excess caused by gap columns)"
          % (len(over), max(over) if over else 1.0))
    cs = defaultdict(lambda: defaultdict(int))
    cg = defaultdict(lambda: defaultdict(int))
    for r in cov_rows:
        cs[r["source"]][r["bucket_strict"]] += 1
        cg[r["source"]][r["bucket_gold"]] += 1
    print("  Triage (strict = the five-bucket criteria, character-for-character as before the change):")
    for src in order:
        if src in cs:
            print("    %-8s %s" % (src, dict(cs[src])))
    print("  Triage (gold = with E_truncated added, gold_cov_cut=%.2f):" % GOLD_COV_CUT)
    for src in order:
        if src in cg:
            print("    %-8s %s" % (src, dict(cg[src])))


if __name__ == "__main__":
    main()
