#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Work out which canonical labels are genuine "synonym convergence points", so as to
decide which nodes the Sankey diagram should show.

The core narrative of the Sankey diagram is "the same class of element goes by a
different name in each of the five libraries, and RLB unifies them". So we need to
pick out the canonical labels that receive several different spellings from several
different sources, rather than simply taking the top-N by sequence count (which would
just surface a pile of labels that only ever had one spelling to begin with).
"""

import collections
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TRACE = os.path.join(os.path.dirname(HERE), "1_trace", "trace_table.tsv")

rows = [l.rstrip("\n").split("\t") for l in open(TRACE)][1:]

# norm -> {raw -> count}, norm -> set of sources
inflow = collections.defaultdict(collections.Counter)
srcs = collections.defaultdict(set)
raw_src = collections.defaultdict(set)
for sp, src, sid, raw, norm, tag, fin in rows:
    inflow[norm][raw] += 1
    srcs[norm].add(src)
    raw_src[(norm, raw)].add(src)

print("=== Convergence ranking: canonical label <- how many distinct raw spellings / from how many sources ===")
print(f"{'canonical label':<26}{'seqs':>8}{'raw':>7}{'src':>5}  representative spelling per source")
scored = []
for norm, c in inflow.items():
    n_seq = sum(c.values())
    n_raw = len(c)
    n_src = len(srcs[norm])
    scored.append((n_src, n_raw, n_seq, norm))
scored.sort(reverse=True)

for n_src, n_raw, n_seq, norm in scored[:25]:
    c = inflow[norm]
    # for each source, pick the spelling that source contributes most of
    per_src = {}
    for raw, cnt in c.most_common():
        for s in raw_src[(norm, raw)]:
            if s not in per_src:
                per_src[s] = (raw if raw else "(empty)", cnt)
    demo = "  ".join(f"{s}:{v[0]}" for s, v in
                     sorted(per_src.items(), key=lambda kv: -kv[1][1])[:5])
    print(f"{norm:<26}{n_seq:>8}{n_raw:>7}{n_src:>5}  {demo[:110]}")

print()
print("=== Per species: how many canonical labels are covered by all five sources ===")
for sp in ["Arabidopsis", "Rice", "Corn", "Fruitfly", "Zebrafish"]:
    sub = [r for r in rows if r[0] == sp]
    s2 = collections.defaultdict(set)
    i2 = collections.defaultdict(collections.Counter)
    for _sp, src, sid, raw, norm, tag, fin in sub:
        s2[norm].add(src)
        i2[norm][raw] += 1
    full = [n for n, ss in s2.items() if len(ss) == 5]
    four = [n for n, ss in s2.items() if len(ss) == 4]
    cov = sum(sum(i2[n].values()) for n in full)
    print(f"{sp:<13}five-source convergence {len(full):>3} labels (covering {cov:>6} seqs, "
          f"{cov / len(sub) * 100:>5.1f}%)   four-source convergence {len(four):>3} labels   "
          f"canonical labels in total {len(s2):>3}")

print()
print("=== The most compelling examples (covered by all five sources, ranked by sequence count) ===")
for sp in ["Rice", "Zebrafish"]:
    sub = [r for r in rows if r[0] == sp]
    s2 = collections.defaultdict(set)
    i2 = collections.defaultdict(collections.Counter)
    rs2 = collections.defaultdict(set)
    for _sp, src, sid, raw, norm, tag, fin in sub:
        s2[norm].add(src)
        i2[norm][raw] += 1
        rs2[(norm, raw)].add(src)
    full = sorted([n for n, ss in s2.items() if len(ss) == 5],
                  key=lambda n: -sum(i2[n].values()))
    print(f"\n-- {sp} --")
    for norm in full[:6]:
        print(f"  {norm}  ({sum(i2[norm].values())} seqs in total)")
        for raw, cnt in i2[norm].most_common(8):
            ss = ",".join(sorted(rs2[(norm, raw)]))
            print(f"      {(raw if raw else '(empty label)'):<26}{cnt:>6}  <- {ss}")
