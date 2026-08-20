#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Check whether the normalized output still carries a "parent class / child class
coexisting" split.

The symptom: for one and the same class of element, some sources get folded into the
parent class (e.g. DNA/MULE) while others keep the child class (e.g. DNA/MULE-MuDR),
so parent and child coexist in the canonical label space and convergence is incomplete.
This is not a plotting problem; it is an inconsistency in the rules of
te_mapping_rules.tsv, and the Sankey diagram merely exposes it.

Criterion: canonical labels A and B both exist, and B has the form "A-xxx" (a
parent-child relationship within the same class).
"""

import collections
import os

HERE = os.path.dirname(os.path.abspath(__file__))
TRACE = os.path.join(os.path.dirname(HERE), "1_trace", "trace_table.tsv")

rows = [l.rstrip("\n").split("\t") for l in open(TRACE)][1:]

norm_cnt = collections.Counter(r[4] for r in rows)
norm_src = collections.defaultdict(collections.Counter)
norm_raw = collections.defaultdict(collections.Counter)
for sp, src, sid, raw, norm, tag, fin in rows:
    norm_src[norm][src] += 1
    norm_raw[norm][(src, raw if raw else "(no label)")] += 1

pairs = []
for parent in norm_cnt:
    for child in norm_cnt:
        if child != parent and child.startswith(parent + "-"):
            pairs.append((parent, child))

# The decisive criterion: do the sources fall lopsidedly onto opposite sides?
# For each source compute child_frac = child-class entries / (parent + child)
#   spread of child_frac across sources > 0.8 -> some sources land entirely on the parent,
#                                     others entirely on the child, so one class of element
#                                     is cut in half by source = a genuine convergence gap
#   small spread                      -> every source uses parent and child in the same
#                                     proportion, i.e. an accepted taxonomic hierarchy
# Merely asking whether the source sets intersect is not enough: CMC has 9 entries of
# noise-level overlap, which would be misjudged as a normal hierarchy.
def source_split(parent, child):
    fracs = {}
    for s in set(norm_src[parent]) | set(norm_src[child]):
        p, c = norm_src[parent].get(s, 0), norm_src[child].get(s, 0)
        if p + c >= 5:
            fracs[s] = c / (p + c)
    if len(fracs) < 2:
        return None, fracs
    return max(fracs.values()) - min(fracs.values()), fracs


disjoint, overlap = [], []
for parent, child in pairs:
    rng, fracs = source_split(parent, child)
    (disjoint if rng is not None and rng > 0.8 else overlap).append(
        (parent, child, rng, fracs))

print("=== A. Sources fall lopsidedly onto opposite sides = a genuine convergence gap ===")
tot_gap = 0
for parent, child, rng, fracs in sorted(disjoint, key=lambda p: -norm_cnt[p[1]]):
    tot_gap += norm_cnt[parent] + norm_cnt[child]
    print(f"\n{parent} ({norm_cnt[parent]})  vs  {child} ({norm_cnt[child]})"
          f"   between-source divergence {rng:.2f}")
    for s, f in sorted(fracs.items(), key=lambda x: x[1]):
        side = "all on parent" if f < 0.1 else ("all on child" if f > 0.9 else "on both sides")
        print(f"    {s:<10}child-class share {f:>5.0%}  {side}  "
              f"(parent {norm_src[parent].get(s,0)} / child {norm_src[child].get(s,0)})")
print(f"\n{len(disjoint)} pairs in total, involving {tot_gap} sequences "
      f"({tot_gap / len(rows) * 100:.1f}% of {len(rows)})")

print()
print("=== B. Proportions consistent across sources = an accepted taxonomic hierarchy, not a gap ===")
for parent, child, rng, fracs in sorted(overlap, key=lambda p: -norm_cnt[p[1]])[:10]:
    r = f"{rng:.2f}" if rng is not None else "n/a"
    print(f"  {parent:<20}{norm_cnt[parent]:>7}   {child:<24}"
          f"{norm_cnt[child]:>7}   divergence {r}")
print(f"  ... {len(overlap)} pairs in total")

print()
print("=== Pair-by-pair breakdown: which side each source lands on, parent or child ===")
for parent, child, _r, _f in sorted(disjoint, key=lambda p: -norm_cnt[p[1]])[:4]:
    print(f"\n-- {parent}  vs  {child} --")
    for lab in (parent, child):
        srcs = "  ".join(f"{s}:{n}" for s, n in norm_src[lab].most_common())
        print(f"  {lab:<26}{norm_cnt[lab]:>7}   sources {srcs}")
    print(f"  raw spellings of {child}:")
    for (s, raw), n in norm_raw[child].most_common(6):
        print(f"      {s:<10}{raw:<28}{n:>6}")
