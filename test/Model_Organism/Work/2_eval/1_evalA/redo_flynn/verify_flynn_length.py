#!/usr/bin/env python3
"""
Verification: prove that the ONLY difference between score_dimA_flynn.py and the
Flynn original shell is the coverage-denominator convention (adaptation A1:
stable FASTA consensus length vs Flynn's order-dependent `head -n1` RM length).

This script re-derives, per gold family, the three Flynn membership booleans
(perfect / good.perfect / present.all) using Flynn's EXACT length convention:
  - Perfect      : per-line RM arithmetic (unchanged; already matches)
  - good.perfect : union(div<5 segs) / (head-n1 length of div<5 summary) > 0.95
  - present.all  : union(div<20 segs) / (head-n1 length of div<20 summary) > 0.8
where head-n1 length = (r_end + r_left) of the FIRST record scanning
[C-strand records in .out order] then [+-strand records in .out order] that
passes the div filter -- exactly what Flynn's `cat c.summary f.summary | awk
div<X | head -n1` does.

It then compares the resulting family SETS to Flynn's actual output files
(perfect.families / good.perfect.families / present.all.families) from the
xcheck dir.  Zero set difference  ==>  implementation is bit-identical to Flynn
except for the documented length choice.

usage: verify_flynn_length.py <out_file> <xcheck_dir>
"""
import sys
from collections import defaultdict

PERFECT_COV = 0.95; PERFECT_TESTCOV = 0.95; PERFECT_DIV = 5.0; PERFECT_PREFILTER = 0.1
GOOD_COV = 0.95; GOOD_DIV = 5.0
PRESENT_COV = 0.8; PRESENT_DIV = 20.0
MERGE_GAP = 10


def parse(path):
    hits = defaultdict(list)
    with open(path) as f:
        for i, line in enumerate(f):
            if i < 3:
                continue
            p = line.split()
            if len(p) < 14:
                continue
            try:
                div = float(p[1]); qs = int(p[5]); qe = int(p[6]); q_left = int(p[7].strip("()"))
                strand = p[8]; gold = p[9]
                if strand == "+":
                    rb = int(p[11]); re = int(p[12]); rl = int(p[13].strip("()"))
                elif strand == "C":
                    rl = int(p[11].strip("()")); re = int(p[12]); rb = int(p[13])
                else:
                    continue
            except (ValueError, IndexError):
                continue
            gt = re + rl
            ms, me = (rb, re) if rb <= re else (re, rb)
            tt = qe + q_left
            if gt <= 0 or tt <= 0:
                continue
            hits[gold].append(dict(strand=strand, div=div, gt=gt, ms=ms, me=me,
                                   gcl=(me - ms) / gt, tcl=(qe - qs) / tt))
    return hits


def union_bases(iv, gap=MERGE_GAP):
    if not iv:
        return 0
    iv = sorted(iv)
    tot = 0; cs, ce = iv[0]
    for s, e in iv[1:]:
        if s <= ce + gap:
            ce = max(ce, e)
        else:
            tot += ce - cs; cs, ce = s, e
    tot += ce - cs
    return tot


def flynn_len(recs, D):
    """head -n1 of [C recs in order] + [+ recs in order] filtered by div<D."""
    seq = [r for r in recs if r["strand"] == "C" and r["div"] < D] + \
          [r for r in recs if r["strand"] == "+" and r["div"] < D]
    return seq[0]["gt"] if seq else None


def load(path):
    try:
        return set(x.strip() for x in open(path) if x.strip())
    except FileNotFoundError:
        return set()


def main():
    out, xdir = sys.argv[1], sys.argv[2]
    hits = parse(out)
    perfect, goodperfect, present = set(), set(), set()
    for fam, recs in hits.items():
        if any(r["tcl"] > PERFECT_PREFILTER and r["gcl"] > PERFECT_COV and
               r["tcl"] > PERFECT_TESTCOV and r["div"] < PERFECT_DIV for r in recs):
            perfect.add(fam)
        l5 = flynn_len(recs, GOOD_DIV)
        if l5:
            b5 = union_bases([(r["ms"], r["me"]) for r in recs if r["div"] < GOOD_DIV])
            if b5 / l5 > GOOD_COV:
                goodperfect.add(fam)
        l20 = flynn_len(recs, PRESENT_DIV)
        if l20:
            b20 = union_bases([(r["ms"], r["me"]) for r in recs if r["div"] < PRESENT_DIV])
            if b20 / l20 > PRESENT_COV:
                present.add(fam)

    fl_perfect = load(f"{xdir}/perfect.families")
    fl_gp = load(f"{xdir}/good.perfect.families")
    fl_present = load(f"{xdir}/present.all.families")

    for name, mine, theirs in [("perfect", perfect, fl_perfect),
                               ("good.perfect", goodperfect, fl_gp),
                               ("present.all", present, fl_present)]:
        only_mine = mine - theirs
        only_fl = theirs - mine
        status = "EXACT MATCH" if not only_mine and not only_fl else "DIFF"
        print(f"[{name:12s}] mine={len(mine)} flynn={len(theirs)}  {status}")
        if only_mine:
            print(f"    only in mine ({len(only_mine)}): {sorted(only_mine)[:6]}")
        if only_fl:
            print(f"    only in flynn ({len(only_fl)}): {sorted(only_fl)[:6]}")


if __name__ == "__main__":
    main()
