#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Per-entry lengths of the gold-standard LINEs in the five species, plus a
"representative entry for plotting" flag (writes a TSV only, draws nothing).

Usage:
    python3 make_gold_lengths.py [outdir]

Default outdir = the directory this script lives in. Upstream is read-only: nothing
under 5_check_LINE is modified and no criterion is recomputed here -- this merely
pulls the gold_len column out of 3_gold_side/gold_side.tsv and concatenates it
vertically, then sets an is_rep flag according to the rule below.

Why this file exists: on 2026-08-19 panel (A) switched the gold standard from a single
median dashed line to a **box** placed alongside the three de novo boxes; a box needs a
five-number summary, whereas q4_xspecies.tsv carries the median only.

★★ What is_rep is, and why it has to exist ★★

The five gold-standard libraries are not the same kind of object (measured; see
6_plot_LINE/README.md section 2.2):

    the libraries for O. sativa / D. rerio / Z. mays / D. melanogaster are **family
        consensus sequences** -- one entry per family, headers of the form
        `Os0044#LINE/Unknown`, with no genomic coordinates;
    A. thaliana's TAIR10 is a set of **coordinate-bearing sequences of individual TE
        copies in the genome**: **all** 31189 entries carry `strand=` and `loc=`, and
        although there are 1447 LINE entries they come from only **12 families**
        (121 copies per family on average), the shortest being 10 bp, with 258 entries
        under 100 bp.

Plotting those 1447 entries directly as a box measures "the length distribution of
genomic copy fragments" (median 302 bp), which is not the same quantity as the
"length of complete elements" measured in the other four libraries; putting them on a
shared vertical axis invites a false horizontal reading.

Arabidopsis is therefore **reduced family-wise**: each family contributes only its
**longest copy in the genome** as its representative (n = 12). Taking the longest
rather than the median or the P90 is an empirical decision -- under the three choices
the median of the 12 representative values is 5466 / 2274 / 353 bp respectively, and
only "longest" lands in the same order of magnitude as the 1991-6588 bp of the other
four species; the median-copy option (353 bp) is still a fragment length, i.e. it does
not solve the problem at all. It is also biologically coherent: genomic LINE copies are
mostly 5'-truncated, so the longest copy is the closest thing to a full-length element.

★ This is a **lower-bound estimate** and must be stated in the figure caption / Methods:
  if a family simply has no near-full-length copy in the genome, its representative
  value will underestimate the true element length. Three families are measurably in
  that situation -- TA12 (only 2 copies, longest 345 bp), ATLINE1_3A (160 copies, none
  reaching 1 kb, longest 896 bp) and TSCL (longest 1226 bp); the representative values
  of the remaining 9 families fall between 4031 and 6843 bp.

The other four species already have one entry per family, so every entry gets
is_rep = YES and the values are identical to those used before this change.

Input (five species):
    5_check_LINE/<dir>/3_gold_side/gold_side.tsv    one row per gold-standard LINE

Output:
    q8_gold_lengths.tsv    species / gold_id / family / gold_len / is_rep
    the row count should be 1447 + 90 + 393 + 32 + 44 = 2006
    of which is_rep == YES should be 12 + 90 + 393 + 32 + 44 = 571

★ Everything is written out, no row is dropped: the 1435 non-representative Arabidopsis
  entries stay in the file (is_rep = NO) for verification and traceability.
"""
import os
import re
import sys
from collections import defaultdict

BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB"
LINE = BASE + "/5_check_LINE"

SPECIES = [
    ("Arabidopsis", "1_Arabidopsis"),
    ("Rice", "2_Rice"),
    ("Zebrafish", "3_Zebrafish"),
    ("Corn", "4_Corn"),
    ("Fruitfly", "5_Fruitfly"),
]
EXPECT_N = {"Arabidopsis": 1447, "Rice": 90, "Zebrafish": 393,
            "Corn": 32, "Fruitfly": 44}

# Species that need family-wise reduction = species whose gold standard is a
# copy-level annotation.
# The criterion has the same origin as XS_GOLD_NA in style_line.py and as
# gold_side_usable in 5_check_LINE/0_bin/summarize.py; here one extra machine-checkable
# piece of hard evidence is added: sequence names of the form AT<digit>TE<digits>_<family>.
COPY_LEVEL = {"Arabidopsis"}
AT_ID = re.compile(r"^AT\dTE\d+_(.+)$")
EXPECT_FAM = {"Arabidopsis": 12}


def read_tsv(path):
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(head):
                rows.append(dict(zip(head, f)))
    return rows


def family_of(sp, gold_id):
    """Family name for copy-level species; consensus libraries have one entry per
    family, so the entry name is returned as is."""
    name = gold_id.partition("#")[0]
    if sp not in COPY_LEVEL:
        return name
    m = AT_ID.match(name)
    if not m:
        sys.exit("Aborted: entry name %s in %s does not match AT<n>TE<n>_<family>" % (name, sp))
    return m.group(1)


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    os.makedirs(outdir, exist_ok=True)

    out = []
    for sp, d in SPECIES:
        rows = read_tsv(os.path.join(LINE, d, "3_gold_side", "gold_side.tsv"))
        bad = [r["gold_class"] for r in rows if r["gold_class"] != "LINE"]
        if bad:
            sys.exit("Aborted: gold_side.tsv of %s contains non-LINE classes: %s" % (sp, set(bad)))
        if len(rows) != EXPECT_N[sp]:
            sys.exit("Aborted: %s should have %d entries, found %d" % (sp, EXPECT_N[sp], len(rows)))

        fam = defaultdict(list)
        for r in rows:
            fam[family_of(sp, r["gold_id"])].append(r)

        if sp in COPY_LEVEL:
            if len(fam) != EXPECT_FAM[sp]:
                sys.exit("Aborted: %s should have %d families, found %d"
                         % (sp, EXPECT_FAM[sp], len(fam)))
            # Each family contributes its longest copy as representative; ties are broken
            # by the lexicographically smallest gold_id so the result is reproducible
            rep = set()
            for f, rs in fam.items():
                best = sorted(rs, key=lambda r: (-int(r["gold_len"]), r["gold_id"]))[0]
                rep.add(best["gold_id"])
        else:
            if len(fam) != len(rows):
                sys.exit("Aborted: %s is a consensus library, yet entry names repeat (%d names / %d entries)"
                         % (sp, len(fam), len(rows)))
            rep = {r["gold_id"] for r in rows}

        for r in rows:
            out.append([sp, r["gold_id"], family_of(sp, r["gold_id"]),
                        r["gold_len"], "YES" if r["gold_id"] in rep else "NO"])

    p = os.path.join(outdir, "q8_gold_lengths.tsv")
    with open(p, "w") as fh:
        fh.write("species\tgold_id\tfamily\tgold_len\tis_rep\n")
        for row in out:
            fh.write("\t".join(row) + "\n")

    n_rep = sum(1 for r in out if r[4] == "YES")
    print("OK: q8_gold_lengths.tsv  %d rows, of which %d representative entries" % (len(out), n_rep))
    for sp, _ in SPECIES:
        tot = sum(1 for r in out if r[0] == sp)
        rep = sum(1 for r in out if r[0] == sp and r[4] == "YES")
        note = "  <- reduced family-wise by longest copy" if sp in COPY_LEVEL else ""
        print("    %-12s all %-5d rep %-5d%s" % (sp, tot, rep, note))


if __name__ == "__main__":
    main()
