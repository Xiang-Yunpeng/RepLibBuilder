#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Module C - Step 2: classification accuracy (filter + pair + score) per tier.

Consumes the RAW blastn from step 1 (raw/<TOOL>.test_vs_gold.m6 [+ gold_vs_test
for optional RBH]) and, for each tier (80/90/95) and each tool, produces:
  <tier>/<TOOL>.pairs.tsv          one row per scored test sequence
  <tier>/<TOOL>.summary.txt        bucket counts + rates + score + diagnostics
  <tier>/<TOOL>.confusion_class.tsv gold_class x test_class (for the Fig.4 heatmap)
  <tier>/summary_all_tools.tsv     one-line-per-tool roll-up for plotting

m6 columns (from step 1 columns.txt):
  0 qseqid 1 sseqid 2 pident 3 nident 4 length 5 mismatch 6 gapopen
  7 qstart 8 qend 9 sstart 10 send 11 evalue 12 bitscore 13 qlen 14 slen
Direction test_vs_gold: query = TEST, subject = GOLD (truth).

Scoring (gold = truth):
  L1  Class match  &  Superfamily exact match
  L2  Class match  &  same lineage (differ only after first '-')      -> "perfect"
  L3a class match  &  superfamily lineage WRONG (both supers known)
  L3b class match  &  superfamily not attempted (either side Super=Unknown)
  L4  Class differs                                                   -> misclassification
  L5a test Class = Unknown  (gold class known)                        -> unclassified / missed
  L5b gold Class = Unknown                                            -> no truth, excluded
Judgeable = L1+L2+L3a+L3b+L4+L5a (L5b excluded). Class accuracy = (L1+L2+L3a+L3b)/judge.
Misclassification rate = L4/judge. Composite = (L1+L2+0.5*(L3a+L3b))/judge.

Multi-species note: pass --lib_root <1_TE_lib> --species <name> to count in-scope/novel
across the new layout (de novo libs are globbed as
<lib_root>/<N_tool>/<species>/*.normalized.fa, so irregular EDTA filenames need no
special-casing and RLB is picked up automatically once present). The legacy single-
species --te_lib flag is still honoured.
"""
import argparse, glob, os, sys
from collections import defaultdict

WHITELIST = {"DNA", "LINE", "LTR", "SINE", "PLE", "RC", "Retroposon", "Unknown"}
UNK = {"unknown", "unclassified", "unspecified", "na", "none", ""}
TIERS = {"80": (80.0, 0.80), "90": (90.0, 0.90), "95": (95.0, 0.95)}  # (min_id%, min_cov)
MIN_ALN = 80

def parse_label(seqid):
    """ 'fam#LTR/Gypsy-x' -> (class='LTR', super='Gypsy-x'); tolerant. """
    raw = seqid.split("#", 1)[1] if "#" in seqid else seqid
    if "/" in raw:
        cls, sup = raw.split("/", 1)
    else:
        cls, sup = raw, ""
    return cls.strip(), sup.strip()

def norm_class(cls):
    # canonical already (dictionary). Map any unknown spelling to 'Unknown'.
    return "Unknown" if cls.lower() in UNK else cls

def super_unknown(sup):
    return sup.lower() in UNK

def lineage(sup):
    return sup.split("-", 1)[0].strip()

def merge_len(intervals):
    if not intervals:
        return 0
    intervals.sort()
    tot = 0; cs, ce = intervals[0]
    for s, e in intervals[1:]:
        if s <= ce + 1:
            ce = max(ce, e)
        else:
            tot += ce - cs + 1; cs, ce = s, e
    return tot + ce - cs + 1

def load_pairs(m6):
    """ group HSPs by (query, subject); return dict -> aggregated metrics. """
    pairs = defaultdict(lambda: {"q": [], "s": [], "nident": 0, "length": 0,
                                 "bits": 0.0, "qlen": 0, "slen": 0})
    if not os.path.exists(m6):
        return pairs
    with open(m6) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 15:
                continue
            q, s = f[0], f[1]
            nid = int(f[3]); ln = int(f[4])
            qs, qe = int(f[7]), int(f[8]); ss, se = int(f[9]), int(f[10])
            bits = float(f[12]); qlen = int(f[13]); slen = int(f[14])
            d = pairs[(q, s)]
            d["q"].append((min(qs, qe), max(qs, qe)))
            d["s"].append((min(ss, se), max(ss, se)))
            d["nident"] += nid; d["length"] += ln; d["bits"] += bits
            d["qlen"], d["slen"] = qlen, slen
    return pairs

def pair_metrics(d):
    qcov_len = merge_len(d["q"]); scov_len = merge_len(d["s"])
    ident = 100.0 * d["nident"] / d["length"] if d["length"] else 0.0
    test_cov = qcov_len / d["qlen"] if d["qlen"] else 0.0   # query = test
    gold_cov = scov_len / d["slen"] if d["slen"] else 0.0   # subject = gold
    aln = d["length"]
    return ident, test_cov, gold_cov, aln, d["bits"]

def bucket(tc, ts, gc, gs):
    if gc == "Unknown":
        return "L5b_gold_unjudgeable"
    if tc == "Unknown":
        return "L5a_unclassified"
    if tc != gc:
        return "L4_misclass"
    if super_unknown(gs) or super_unknown(ts):
        return "L3b_super_unattempted"
    if ts == gs:
        return "L1_perfect"
    if lineage(ts) == lineage(gs):
        return "L2_near_perfect"
    return "L3a_super_mismatch"

ORDER = ["L1_perfect", "L2_near_perfect", "L3a_super_mismatch", "L3b_super_unattempted",
         "L4_misclass", "L5a_unclassified", "L5b_gold_unjudgeable"]

def best_partner(pairs, min_id, min_cov, cov_mode):
    """ for each query, best subject passing the tier; return {q: (s, metrics)}. """
    best = {}
    for (q, s), d in pairs.items():
        ident, tcov, gcov, aln, bits = pair_metrics(d)
        if cov_mode == "reciprocal":
            cov_ok = (tcov >= min_cov and gcov >= min_cov)
        elif cov_mode == "shorter":
            shorter = tcov if d["qlen"] <= d["slen"] else gcov
            cov_ok = shorter >= min_cov
        else:  # query
            cov_ok = tcov >= min_cov
        if ident >= min_id and cov_ok and aln >= MIN_ALN:
            if q not in best or bits > best[q][1]["bits"]:
                best[q] = (s, {"ident": ident, "tcov": tcov, "gcov": gcov, "bits": bits})
    return best

def count_classes(fa):
    """ count whitelist test seqs (denominator for 'novel'). """
    n = 0
    if not fa or not os.path.exists(fa):
        return None
    with open(fa) as fh:
        for line in fh:
            if line.startswith(">"):
                cls, _ = parse_label(line[1:].split()[0])
                if norm_class(cls) in WHITELIST:
                    n += 1
    return n

def run(tool, raw_dir, out_dir, cov_mode, do_rbh, test_fa):
    tvg = os.path.join(raw_dir, f"{tool}.test_vs_gold.m6")
    gvt = os.path.join(raw_dir, f"{tool}.gold_vs_test.m6")
    pairs_tg = load_pairs(tvg)
    pairs_gt = load_pairs(gvt) if do_rbh else None
    in_scope = count_classes(test_fa)
    rollup = []
    for tier, (min_id, min_cov) in TIERS.items():
        td = os.path.join(out_dir, tier); os.makedirs(td, exist_ok=True)
        best = best_partner(pairs_tg, min_id, min_cov, cov_mode)
        # optional strict RBH: keep only mutual best
        rbh_kept = None
        if do_rbh:
            best_rev = best_partner(pairs_gt, min_id, min_cov, cov_mode)
            rbh_kept = {q for q, (s, _) in best.items()
                        if best_rev.get(s, (None,))[0] == q}
        counts = defaultdict(int)
        sf_known_total = sf_known_agree = 0
        conf = defaultdict(int)  # (gold_class, test_class)
        rows = []
        for q, (s, m) in best.items():
            tc, ts = parse_label(q); gc, gs = parse_label(s)
            tc, gc = norm_class(tc), norm_class(gc)
            if tc not in WHITELIST or gc not in WHITELIST:
                continue
            b = bucket(tc, ts, gc, gs)
            counts[b] += 1
            conf[(gc, tc)] += 1
            if b in ("L1_perfect", "L2_near_perfect", "L3a_super_mismatch"):
                sf_known_total += 1
                if b in ("L1_perfect", "L2_near_perfect"):
                    sf_known_agree += 1
            rows.append([q, s, f"{m['ident']:.1f}", f"{m['tcov']:.3f}",
                         f"{m['gcov']:.3f}", tc, ts, gc, gs, b,
                         "RBH" if (rbh_kept and q in rbh_kept) else
                         ("." if do_rbh else "NA")])
        # write per-sequence
        with open(os.path.join(td, f"{tool}.pairs.tsv"), "w") as fh:
            fh.write("test_id\tgold_id\tident\ttest_cov\tgold_cov\ttest_class"
                     "\ttest_super\tgold_class\tgold_super\tbucket\trbh\n")
            for r in sorted(rows, key=lambda x: (x[9], x[7])):
                fh.write("\t".join(r) + "\n")
        # confusion matrix
        cls_axis = ["LTR", "LINE", "SINE", "DNA", "RC", "PLE", "Retroposon", "Unknown"]
        with open(os.path.join(td, f"{tool}.confusion_class.tsv"), "w") as fh:
            fh.write("gold\\test\t" + "\t".join(cls_axis) + "\n")
            for g in cls_axis:
                fh.write(g + "\t" + "\t".join(str(conf.get((g, t), 0))
                                              for t in cls_axis) + "\n")
        # numbers
        n = {k: counts.get(k, 0) for k in ORDER}
        matched = sum(n.values())
        judge = matched - n["L5b_gold_unjudgeable"]
        l3 = n["L3a_super_mismatch"] + n["L3b_super_unattempted"]
        cls_ok = n["L1_perfect"] + n["L2_near_perfect"] + l3
        score = (n["L1_perfect"] + n["L2_near_perfect"] + 0.5 * l3) / judge if judge else 0.0
        novel = (in_scope - matched) if in_scope is not None else None
        rbh_n = len(rbh_kept) if do_rbh else None
        with open(os.path.join(td, f"{tool}.summary.txt"), "w") as fh:
            def w(line=""): fh.write(line + "\n")
            w(f"==== Module C classification : {tool}  tier={tier} ({min_id:.0f}/{int(min_cov*100)}, cov={cov_mode}) ====")
            if in_scope is not None:
                w(f"in-scope test seqs (whitelist) : {in_scope}")
            w(f"matched to gold (best hit)     : {matched}" + (f"   novel/unmatched: {novel}" if novel is not None else ""))
            if do_rbh:
                w(f"  of which mutual best (RBH)   : {rbh_n}")
            w(f"judgeable (excl. L5b gold=Unk) : {judge}")
            w("")
            for k in ORDER:
                w(f"  {k:24s}: {n[k]:6d}  ({100.0*n[k]/matched if matched else 0:5.1f}% of matched)")
            w("")
            w(f"Class accuracy (L1+L2+L3a+L3b)/judge: {100.0*cls_ok/judge if judge else 0:.2f}%")
            w(f"MISCLASS rate    L4/judge          : {100.0*n['L4_misclass']/judge if judge else 0:.2f}%   <- EDTA-comparable element-level")
            w(f"Unclassified     L5a/judge         : {100.0*n['L5a_unclassified']/judge if judge else 0:.2f}%   -> feeds dimension E")
            w(f"Superfamily concordance (both known): {100.0*sf_known_agree/sf_known_total if sf_known_total else 0:.2f}%  ({sf_known_agree}/{sf_known_total})")
            w(f"Composite score (L1+L2+0.5*(L3a+L3b))/judge: {score:.4f}")
        rollup.append({"tool": tool, "tier": tier, "matched": matched, "judge": judge,
                       **n, "class_acc": 100.0*cls_ok/judge if judge else 0,
                       "misclass": 100.0*n["L4_misclass"]/judge if judge else 0,
                       "unclass": 100.0*n["L5a_unclassified"]/judge if judge else 0,
                       "sf_conc": 100.0*sf_known_agree/sf_known_total if sf_known_total else 0,
                       "score": score, "novel": novel if novel is not None else -1})
        print(f"{tool} tier {tier}: matched={matched} judge={judge} "
              f"L1={n['L1_perfect']} L2={n['L2_near_perfect']} L3a={n['L3a_super_mismatch']} L3b={n['L3b_super_unattempted']} "
              f"L4={n['L4_misclass']} L5a={n['L5a_unclassified']} L5b={n['L5b_gold_unjudgeable']} "
              f"| misclass={100.0*n['L4_misclass']/judge if judge else 0:.1f}% "
              f"score={score:.3f}")
    return rollup

# ---- multi-species lib resolution (new layout) -----------------------------
# tool KEY -> subdir under <lib_root> (= 1_TE_lib). The 4 RLB 2x2 variants keep
# their filesystem-safe KEY (= RM out dir name) as both the label and dir stem.
TOOL_DIRS = {"HiTE": "2_HiTE", "EDTA": "3_EDTA", "RM2": "4_RM2",
             "repair_cluster":     "5_repair_cluster",
             "repair_nocluster":   "6_repair_nocluster",
             "norepair_cluster":   "7_norepair_cluster",
             "norepair_nocluster": "8_norepair_nocluster"}
# the 4 variant keys whose lib file is <prefix>_<key>.fa, NOT *.normalized.fa
VARIANT_KEYS = {"repair_cluster", "repair_nocluster",
                "norepair_cluster", "norepair_nocluster"}

def resolve_test_fa(lib_root, tool, species):
    """ glob the single lib fasta for a tool/species; None if 0 or >1.
    De novo tools -> *.normalized.fa ; the 4 RLB variants -> *_<key>.fa
    (anchored so *_repair_cluster.fa can't catch <prefix>_norepair_cluster.fa
    and never the sibling <genome>.fa.out). """
    d = os.path.join(lib_root, TOOL_DIRS.get(tool, tool), species)
    pat = f"*_{tool}.fa" if tool in VARIANT_KEYS else "*.normalized.fa"
    hits = sorted(glob.glob(os.path.join(d, pat)))
    return hits[0] if len(hits) == 1 else None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw_dir", required=True)
    ap.add_argument("--out_dir", required=True, help="04.evalC dir; writes 80/90/95 subdirs")
    ap.add_argument("--tools", nargs="+", default=["EDTA", "HiTE", "RM2"])
    ap.add_argument("--cov_mode", choices=["reciprocal", "shorter", "query"], default="reciprocal")
    ap.add_argument("--rbh", action="store_true", help="also flag mutual-best-hit pairs")
    ap.add_argument("--lib_root", default=None,
                    help="1_TE_lib root; with --species, counts in-scope/novel via the new layout")
    ap.add_argument("--species", default=None, help="species subdir name under each tool dir")
    ap.add_argument("--te_lib", default=None, help="(legacy single-species) TE_lib dir, to count in-scope/novel")
    a = ap.parse_args()
    libmap = {}
    if a.lib_root and a.species:
        for tool in a.tools:
            p = resolve_test_fa(a.lib_root, tool, a.species)
            if p:
                libmap[tool] = p
    elif a.te_lib:
        libmap = {
            "EDTA": os.path.join(a.te_lib, "EDTA", "Arabidopsis_thaliana.fa.mod.EDTA.TElib.normalized.fa"),
            "HiTE": os.path.join(a.te_lib, "HiTE", "all_TE.normalized.fa"),
            "RM2":  os.path.join(a.te_lib, "RM2", "Arabidopsis_thaliana_db-families.normalized.fa"),
        }
    all_roll = []
    for tool in a.tools:
        all_roll += run(tool, a.raw_dir, a.out_dir, a.cov_mode, a.rbh, libmap.get(tool))
    # combined rollup per tier
    cols = ["tool", "tier", "matched", "judge", *ORDER, "class_acc", "misclass",
            "unclass", "sf_conc", "score", "novel"]
    by_tier = defaultdict(list)
    for r in all_roll:
        by_tier[r["tier"]].append(r)
    for tier, rs in by_tier.items():
        with open(os.path.join(a.out_dir, tier, "summary_all_tools.tsv"), "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rs:
                fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
    print(f"\nDone. Per-tier outputs in {a.out_dir}/80|90|95/")

if __name__ == "__main__":
    main()
