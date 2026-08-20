#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""strict regression check: the five-bucket set must stay character-for-character identical
across the change of criteria.

Usage: check_strict_regression.py <2_classify directory before the change> <output directory after the change>

bucket_strict is a verbatim copy of the pre-change assign(); the newly added gold-side columns take
part in none of its branches, so not a single one of its numbers should move. This script checks
exactly that, on three levels:

  1. The first 28 columns of coverage.tsv (seq_id ... bucket), compared row by row, byte by byte
     -- the hardest level: shifted columns, drifting values and reordered rows are all caught here.
  2. Whether the new column bucket_strict equals the old column bucket everywhere.
  3. Whether the strict block of buckets.tsv (the n_ and bp_ five buckets) equals the old buckets.tsv.
     The old table has no judgement column and the new one does, so values are taken by column name,
     not by column number.

Any inconsistency at any level gives exit code 1.
"""
import sys

N_KEEP = 28   # number of columns in coverage.tsv before the change, i.e. the length of the prefix that "must not change by one character"
BUCKETS5 = ["A_true_SINE", "B1_chimeric", "B2_overextended",
            "C_mislabeled", "D_unresolved"]

fail = 0


def check(name, ok, detail=""):
    global fail
    print("%-4s %s%s" % ("OK" if ok else "FAIL", name, ("  " + detail) if detail else ""))
    if not ok:
        fail += 1


def read_tsv(path):
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    return head, rows


def main():
    if len(sys.argv) != 3:
        print("Usage: check_strict_regression.py <pre-change directory> <post-change directory>")
        sys.exit(2)
    old_dir, new_dir = sys.argv[1:3]

    oh, orow = read_tsv(old_dir + "/coverage.tsv")
    nh, nrow = read_tsv(new_dir + "/coverage.tsv")

    check("old coverage.tsv column count == %d" % N_KEEP, len(oh) == N_KEEP, "observed %d" % len(oh))
    check("first %d header fields of the new coverage.tsv are character-identical" % N_KEEP,
          nh[:N_KEEP] == oh, "new header prefix %s" % ("identical" if nh[:N_KEEP] == oh else nh[:N_KEEP]))
    check("new coverage.tsv only adds columns, never drops any", len(nh) > N_KEEP,
          "old %d columns -> new %d columns, added %s" % (len(oh), len(nh), ",".join(nh[N_KEEP:])))
    check("row counts agree", len(orow) == len(nrow), "old %d rows / new %d rows" % (len(orow), len(nrow)))

    # ---- 1. first 28 columns, row by row and byte by byte ----
    diff1 = [i for i, (a, b) in enumerate(zip(orow, nrow), 1) if a != b[:N_KEEP]]
    check("first %d columns of coverage.tsv identical row by row, byte by byte" % N_KEEP, not diff1,
          "%d rows differ, first at row %s" % (len(diff1), diff1[0] if diff1 else "-"))

    # ---- 2. bucket_strict == bucket ----
    ni = {c: i for i, c in enumerate(nh)}
    if "bucket_strict" not in ni:
        check("new coverage.tsv contains a bucket_strict column", False)
    else:
        diff2 = [r[ni["seq_id"]] for r in nrow if r[ni["bucket_strict"]] != r[ni["bucket"]]]
        check("bucket_strict equals bucket everywhere", not diff2, "%d entries differ" % len(diff2))

    # ---- 3. strict block of buckets.tsv ----
    obh, obr = read_tsv(old_dir + "/buckets.tsv")
    nbh, nbr = read_tsv(new_dir + "/buckets.tsv")
    oi = {c: i for i, c in enumerate(obh)}
    nbi = {c: i for i, c in enumerate(nbh)}
    check("old buckets.tsv has no judgement column", "judgement" not in oi)
    check("new buckets.tsv has a judgement column", "judgement" in nbi)

    new_strict = {r[nbi["source"]]: r for r in nbr if r[nbi["judgement"]] == "strict"}
    old_by_src = {r[oi["source"]]: r for r in obr}
    check("set of sources in the strict block matches the old table", set(new_strict) == set(old_by_src),
          "old %s / new %s" % (sorted(old_by_src), sorted(new_strict)))

    bad = []
    for src in sorted(old_by_src):
        if src not in new_strict:
            continue
        o, n = old_by_src[src], new_strict[src]
        for col in ["n_total", "bp_total"] + \
                   ["n_" + b for b in BUCKETS5] + ["bp_" + b for b in BUCKETS5]:
            if o[oi[col]] != n[nbi[col]]:
                bad.append("%s.%s old=%s new=%s" % (src, col, o[oi[col]], n[nbi[col]]))
    check("the 12 numeric columns of the strict block of buckets.tsv are character-identical", not bad, "; ".join(bad))

    # E_truncated in the strict block must be identically 0 (it is a bucket that only the gold criterion has)
    if "n_E_truncated" in nbi:
        nz = [r[nbi["source"]] for r in nbr
              if r[nbi["judgement"]] == "strict" and r[nbi["n_E_truncated"]] != "0"]
        check("n_E_truncated is identically 0 in the strict block", not nz, ",".join(nz))

    # ---- 4. the three strict cutoffs of threshold_sensitivity.tsv ----
    oth, otr = read_tsv(old_dir + "/threshold_sensitivity.tsv")
    nth, ntr = read_tsv(new_dir + "/threshold_sensitivity.tsv")
    oti = {c: i for i, c in enumerate(oth)}
    nti = {c: i for i, c in enumerate(nth)}
    old_ts = {(r[oti["sine_frac_cut"]], r[oti["source"]]): r for r in otr}
    new_ts = {(r[nti["cut"]], r[nti["source"]]): r
              for r in ntr if r[nti["judgement"]] == "strict_sine_frac"}
    check("number of strict rows in the sensitivity table matches the old table", len(old_ts) == len(new_ts),
          "old %d / new %d" % (len(old_ts), len(new_ts)))
    bad2 = []
    for k, o in old_ts.items():
        n = new_ts.get(k)
        if n is None:
            bad2.append("missing %s" % (k,))
            continue
        for b in BUCKETS5:
            if o[oti["n_" + b]] != n[nti["n_" + b]]:
                bad2.append("%s.%s old=%s new=%s" % (k, b, o[oti["n_" + b]], n[nti["n_" + b]]))
    check("five buckets at the three strict cutoffs of the sensitivity table are character-identical", not bad2, "; ".join(bad2[:5]))

    print()
    if fail:
        print("Conclusion: the strict regression check **fails**, %d items failed." % fail)
        sys.exit(1)
    print("Conclusion: the strict regression check shows zero differences.")


if __name__ == "__main__":
    main()
