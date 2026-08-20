#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent verification of the results of 2_check_SINE, following a different implementation path
from the main scripts.

Usage: verify_sine.py <2_check_SINE root directory> <merged.fa> <gold.fa>

Verification items:
  1. Number of entries of class SINE in the merged library (counted independently)
  2. Whether the entry count and the per-entry lengths of SINE_query.fa agree with SINE_query.tsv
  3. Whether every qseqid in the m6 belongs to the query set
  4. Covered base counts recomputed with a "set of positions", compared entry by entry with the
     interval-merging method
  5. Whether the counts and base counts of buckets.tsv equal the totals from coverage.tsv
     (the first column judgement splits it into a strict block and a gold block; both are checked)
  6. Number and length range of SINE entries in the gold standard library (if 0, the main script must
     abort, and this is counted as a failure here too)
  7. Whether best_aln / best_ident really are the values "of the winning HSP itself"
     (the query span of that HSP <= qlen; any excess of best_aln over qlen can only be gap columns)
  8. dom_class / dom_bp / dom_tie recomputed with the set-of-positions method; ties must be awarded to
     non-SINE
"""
import os
import sys
from collections import defaultdict

FAIL = 0


def check(name, ok, detail=""):
    global FAIL
    if ok:
        print("OK   %s %s" % (name, detail))
    else:
        FAIL += 1
        print("Error: %s %s" % (name, detail))


def read_fasta(path):
    ident, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if ident is not None:
                    yield ident, "".join(buf)
                ident, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip())
    if ident is not None:
        yield ident, "".join(buf)


def main():
    base, merged, gold = sys.argv[1], sys.argv[2], sys.argv[3]

    # 1. count the SINEs of the merged library independently
    n_sine = 0
    by_src = defaultdict(int)
    for ident, _ in read_fasta(merged):
        label = ident.partition("#")[2]
        if label.split("/")[0] == "SINE":
            n_sine += 1
            by_src[ident.split("_", 1)[0]] += 1
    print("Independent recount: %d SINE entries in the merged library %s" % (n_sine, dict(by_src)))

    # 2. consistency between fasta and tsv
    fa = {i: len(s) for i, s in read_fasta(os.path.join(base, "0_extract/SINE_query.fa"))}
    tsv = {}
    with open(os.path.join(base, "0_extract/SINE_query.tsv")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            tsv[f[0]] = int(f[5])
    check("fasta entry count == tsv row count", len(fa) == len(tsv), "(%d vs %d)" % (len(fa), len(tsv)))
    check("fasta entry count == independent recount", len(fa) == n_sine, "(%d vs %d)" % (len(fa), n_sine))
    bad = [k for k in fa if tsv.get(k) != fa[k]]
    check("per-entry lengths agree", not bad, "%d entries differ" % len(bad))

    # 3. membership of the qseqids in the m6
    m6 = os.path.join(base, "1_blastn/SINE_vs_gold.m6")
    qids, nrow = set(), 0
    hsp = defaultdict(list)
    hsp_all = defaultdict(list)
    with open(m6) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 15:
                continue
            nrow += 1
            qids.add(f[0])
            cls = f[1].partition("#")[2].split("/")[0] or "Unknown"
            hsp[(f[0], cls)].append((min(int(f[7]), int(f[8])), max(int(f[7]), int(f[8]))))
            hsp_all[f[0]].append((float(f[12]), f[1], int(f[4]), float(f[2]),
                                  abs(int(f[8]) - int(f[7])) + 1))
    check("every qseqid in the m6 is inside the query set", qids <= set(fa), "%d queries in the m6 / %d rows in total" % (len(qids), nrow))

    # 4. recompute coverage with the set-of-positions method and compare against coverage.tsv
    recomputed = {}
    for (q, cls), spans in hsp.items():
        pos = set()
        for s, e in spans:
            pos.update(range(s, e + 1))
        recomputed[(q, cls)] = len(pos)
    cov_rows = []
    with open(os.path.join(base, "2_classify/coverage.tsv")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(head)}
        for line in fh:
            cov_rows.append(line.rstrip("\n").split("\t"))
    mism = []
    for r in cov_rows:
        q = r[idx["seq_id"]]
        if int(r[idx["sine_bp"]]) != recomputed.get((q, "SINE"), 0):
            mism.append(q)
    check("sine_bp reproduced by the set-of-positions method", not mism, "%d entries differ" % len(mism))

    # other_bp is recomputed as well (union of the non-SINE hits)
    other_re = {}
    for (q, cls), spans in hsp.items():
        if cls == "SINE":
            continue
        pos = other_re.setdefault(q, set())
        for s, e in spans:
            pos.update(range(s, e + 1))
    mism2 = [r[idx["seq_id"]] for r in cov_rows
             if int(r[idx["other_bp"]]) != len(other_re.get(r[idx["seq_id"]], set()))]
    check("other_bp reproduced by the set-of-positions method", not mism2, "%d entries differ" % len(mism2))

    # 5. cross-check the totals of buckets.tsv
    #    The first column of buckets.tsv is judgement (a strict block and a gold block); the source column is
    #    taken by header name, not by position.
    #    The strict block is checked against the bucket_strict column of coverage.tsv, the gold block against bucket_gold.
    #    Bucket names are taken from the n_* columns of the header on the fly, not hard-coded, so adding a bucket
    #    upstream requires no change here.
    JCOL = {"strict": "bucket_strict", "gold": "bucket_gold"}
    cnt = defaultdict(lambda: defaultdict(int))
    bpsum = defaultdict(lambda: defaultdict(int))
    for r in cov_rows:
        for j, c in JCOL.items():
            cnt[(j, r[idx["source"]])][r[idx[c]]] += 1
            bpsum[(j, r[idx["source"]])][r[idx[c]]] += int(r[idx["qlen"]])
    bad_b = []
    n_cell = 0
    with open(os.path.join(base, "2_classify/buckets.tsv")) as fh:
        bh = fh.readline().rstrip("\n").split("\t")
        bi = {c: i for i, c in enumerate(bh)}
        buckets = [c[2:] for c in bh if c.startswith("n_") and c != "n_total"]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            key = (f[bi["judgement"]], f[bi["source"]])
            for b in buckets:
                n_cell += 2
                if int(f[bi["n_" + b]]) != cnt[key][b]:
                    bad_b.append("%s/%s n_%s" % (key[0], key[1], b))
                if int(f[bi["bp_" + b]]) != bpsum[key][b]:
                    bad_b.append("%s/%s bp_%s" % (key[0], key[1], b))
    check("buckets.tsv agrees with the totals of coverage.tsv (both the strict and the gold block)", not bad_b,
          "%d numbers checked, %d mismatched" % (n_cell, len(bad_b)))
    if bad_b:
        print("     mismatch details: %s" % ", ".join(bad_b[:10]))

    # 6. gold standard SINEs (when 0 the main script must abort, and this counts as a failure here too)
    gl = [len(s) for i, s in read_fasta(gold) if i.partition("#")[2].split("/")[0] == "SINE"]
    check("the gold standard library contains entries of class SINE", len(gl) > 0, "n=%d" % len(gl))
    if gl:
        print("Gold standard SINEs: n=%d min=%d max=%d mean=%.1f" % (
            len(gl), min(gl), max(gl), sum(gl) / len(gl)))

    # 7. best_aln / best_ident must come from the winning HSP itself
    #    Note that best_aln is a count of alignment columns and includes query-side gap columns, so it is allowed
    #    to be slightly larger than qlen; the real hard invariant is that the query span of that HSP <= qlen and
    #    that the alignment column count >= the query span.
    bad_top = []
    over = []
    for r in cov_rows:
        q = r[idx["seq_id"]]
        qlen_r = int(r[idx["qlen"]])
        if r[idx["best_gold"]] == ".":
            if hsp_all.get(q):
                bad_top.append(q)
            continue
        top = max(h[0] for h in hsp_all[q])
        cand = [h for h in hsp_all[q] if h[0] == top]
        if r[idx["best_gold"]] not in [h[1] for h in cand]:
            bad_top.append(q)
            continue
        hit = [h for h in cand
               if int(r[idx["best_aln"]]) == h[2]
               and abs(float(r[idx["best_ident"]]) - h[3]) <= 0.15]
        if not hit:
            bad_top.append(q)
            continue
        h = hit[0]
        if h[4] > qlen_r or h[2] < h[4]:
            bad_top.append(q)
        if h[2] > qlen_r:
            over.append(h[2] / qlen_r)
    check("best_gold/best_aln/best_ident come from the single highest-scoring HSP", not bad_top,
          "%d entries mismatched" % len(bad_top))
    check("any excess of best_aln over qlen can only be gap columns (ratio < 1.5)",
          all(x < 1.5 for x in over),
          "%d entries exceed it, maximum ratio %.3f" % (len(over), max(over) if over else 1.0))

    # 8. dom_class / dom_bp / dom_tie recomputed with the set-of-positions method; ties awarded to non-SINE
    per_q = defaultdict(dict)
    for (q, cls), n in recomputed.items():
        per_q[q][cls] = n
    bad_dom = []
    n_tie_re = 0
    for r in cov_rows:
        q = r[idx["seq_id"]]
        per = per_q.get(q, {})
        if not per:
            if r[idx["dom_class"]] != "." or int(r[idx["dom_bp"]]) != 0:
                bad_dom.append(q)
            continue
        top = max(per.values())
        tied = sorted(c for c, v in per.items() if v == top)
        if len(tied) > 1:
            n_tie_re += 1
        want = [c for c in tied if c != "SINE"] or tied
        if (int(r[idx["dom_bp"]]) != top or r[idx["dom_class"]] != want[0]
                or r[idx["dom_tie"]] != ("YES" if len(tied) > 1 else "NO")):
            bad_dom.append(q)
    check("dom_class/dom_bp/dom_tie reproduced (ties awarded to non-SINE)", not bad_dom,
          "%d entries differ; %d ties in the independent recount" % (len(bad_dom), n_tie_re))

    print()
    print("Verification finished, %d items failed" % FAIL)
    sys.exit(1 if FAIL else 0)


if __name__ == "__main__":
    main()
