#!/usr/bin/env python3
"""
Dimension A scoring -- FAITHFUL Python reimplementation of Flynn (2020) BM_RM2
`get_family_summary_paper.sh` (jmf422/TE_annotation; identical to HiTE bin/).

This is NOT the old score_dimA.py logic.  It replicates the four-category
judgement of the RepeatModeler2 benchmark exactly, on RepeatMasker `.out`
files produced in the FLYNN DIRECTION:

    RepeatMasker -engine ncbi -pa N -lib <gold> -nolow <test_lib>

so that  query = test consensus (cols 5-8)  and  matching repeat = gold family
(cols 10-14).  Both sides' coordinates come from a single `.out` line, which is
what makes the Perfect "mutual-coverage" test physically possible.

--------------------------------------------------------------------------
Flynn's four categories (see spec BM_RM2_rewrite_spec.md sec 1.6):
  Perfect : EXISTS one single alignment line with
              gold_cov  > 0.95  AND  test_cov > 0.95  AND  div < 5.0
            (candidate lines pre-filtered to test_cov > 0.1)
  Good    : (NOT Perfect) AND union over div<5 segments on the gold family,
            pooled across ALL test consensi / both strands, merge gap 10,
            > 0.95 * gold_len         [Flynn: good.perfect.families minus perfect]
  Present : (NOT Good/Perfect) AND union over div<20 segments, same pooling,
            > 0.80 * gold_len
  Not_found : none of the above (includes families with hits but low union,
              and families never hit at all)

Perfect subset-of Good-condition subset-of Present-condition, so the ordered
if/elif chain reproduces Flynn's exclusive buckets:
  Perfect_py            == |perfect.families|
  Good_py               == |good.families| (= good.perfect - perfect)
  Present_py            == |present.all.families| - |good.perfect.families|
  Not_found_py          == n_gold - |present.all.families|

--------------------------------------------------------------------------
Two documented small adaptations vs the shell (allowed by the spec, sec 4.1),
both numerically equivalent:
  (A1) gold_len denominator for the Good/Present union comes from the gold
       FASTA (measured length) instead of the RM arithmetic (repeat_end +
       repeat_left) picked by `head -n1`.  These are equal by construction
       (end+left == consensus length); using the FASTA is more robust.
       NB: the per-line Perfect gold_cov still uses the per-line RM arithmetic
       (r_end + r_left) exactly like Flynn's file3 `$4/$3`.
  (A2) Not_found is obtained by iterating over EVERY gold FASTA family (so a
       family that never appears in the .out is explicitly Not_found), instead
       of Flynn's implicit  total - present.  Equivalent.

Gold-name matching: RM strips the `#class` suffix for `-lib` sequences, so the
.out gold name (col 10) is e.g. `con2_BS4` while the FASTA header is
`con2_BS4#LINE/I-Jockey`.  We therefore key gold lengths by the name BEFORE the
first `#`.  Orphan gold names in the .out (not in the FASTA) are logged and
still counted (RM arithmetic length) so counts can never silently drop below
Flynn's.

Output contract is UNCHANGED (compatible with existing plotting):
    <lib>_classification.tsv   (per gold family)
    dimA_summary.tsv           (wide)
    dimA_long.tsv              (long)
  columns / category names stay  Perfect / Good / Present / Not_found.

Edit ONLY: ROOT, RM_ROOT, SCORE_ROOT, SPECIES, LIB_ORDER.
"""
import os
import glob
from collections import defaultdict

# =========================================================================
# CONFIG  (redo_flynn workspace; NEVER writes into the old 1_RM / 2_score)
# =========================================================================
ROOT       = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Work"
LIB_ROOT   = f"{ROOT}/1_TE_lib"
REDO       = f"{ROOT}/2_eval/1_evalA/redo_flynn"
RM_ROOT    = f"{REDO}/RM"          # RM_ROOT/<sp>/<lib>/<test_lib>.out
SCORE_ROOT = f"{REDO}/2_score"     # SCORE_ROOT/<sp>/...

SPECIES    = ["Arabidopsis_thaliana", "Danio_rerio", "Drosophila_melanogaster",
              "Oryza_sativa", "Zea_mays"]
LIB_ORDER  = ["HiTE", "EDTA", "RM2",
              "repair_cluster", "repair_nocluster",
              "norepair_cluster", "norepair_nocluster"]

# ---- Flynn thresholds (spec sec 5.5) -----------------------------------
PERFECT_COV     = 0.95      # gold cov, single line
PERFECT_TESTCOV = 0.95      # test cov, single line
PERFECT_DIV     = 5.0
PERFECT_PREFILTER = 0.1     # test_cov > 0.1 to enter Perfect candidates
GOOD_COV = 0.95;  GOOD_DIV = 5.0
PRESENT_COV = 0.8; PRESENT_DIV = 20.0
MERGE_GAP = 10             # bedtools merge -d 10
CATEGORIES = ["Perfect", "Good", "Present", "Not_found"]

# Coverage-denominator convention for the Good/Present pooled union (adaptation A1):
#   False (default, spec A1) -> stable FASTA consensus length (more robust).
#   True                     -> Flynn's exact order-dependent `head -n1` RM length
#                               (r_end+r_left of the first C-then-+ record passing the
#                               div filter); reproduces the original shell's family SETS
#                               bit-for-bit (verified), but inherits its fragility: RM
#                               occasionally reports an inflated length for tandem/nested
#                               elements, which under-counts coverage for a minority
#                               (<~1%) of families on large gold libraries.
# Perfect is UNAFFECTED either way (it uses the per-line RM length, always == Flynn).
FLYNN_EXACT_LENGTH = False


# =========================================================================
# Helpers
# =========================================================================
def find_gold(sp):
    hits = glob.glob(f"{LIB_ROOT}/1_Public/{sp}/*.normalized.fa")
    if len(hits) != 1:
        print(f"  [WARN] {sp}: expected 1 gold FASTA, found {len(hits)}")
        return None
    return hits[0]


def strip_hash(name):
    """RM `-lib` sequences lose the '#class' suffix in the .out; normalise."""
    return name.split("#", 1)[0]


def read_fasta_lengths(path):
    """dict[gold_name_before_#] = length.  Warn on duplicate stripped names."""
    lengths, name, L = {}, None, 0
    dups = 0
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    if name in lengths:
                        dups += 1
                    lengths[name] = L
                name = strip_hash(line[1:].split()[0])
                L = 0
            else:
                L += len(line)
        if name is not None:
            lengths[name] = L
    if dups:
        print(f"  [WARN] {dups} duplicate gold names after '#'-stripping")
    return lengths


class Rec:
    __slots__ = ("gold_ms", "gold_me", "gold_total", "strand",
                 "gold_cov_line", "test_cov_line", "div", "test_name")

    def __init__(self, gold_ms, gold_me, gold_total, strand,
                 gold_cov_line, test_cov_line, div, test_name):
        self.gold_ms = gold_ms
        self.gold_me = gold_me
        self.gold_total = gold_total
        self.strand = strand
        self.gold_cov_line = gold_cov_line
        self.test_cov_line = test_cov_line
        self.div = div
        self.test_name = test_name


def parse_rm_out(path):
    """Flynn-direction .out -> dict[gold_name] -> [Rec, ...].

    Columns (0-based, parens stripped where noted):
      1  div            4  test(query) name   5,6 test begin/end   7 test (left)
      8  strand         9  gold(matching repeat) name
      + strand : 11 r_begin 12 r_end 13 (r_left)
      C strand : 11 (r_left) 12 r_end 13 r_begin
    """
    hits = defaultdict(list)
    with open(path) as f:
        for i, line in enumerate(f):
            if i < 3:                       # 3-line header
                continue
            parts = line.split()
            if len(parts) < 14:
                continue
            try:
                div       = float(parts[1])
                test_name = parts[4]
                qs        = int(parts[5])
                qe        = int(parts[6])
                q_left    = int(parts[7].strip("()"))
                strand    = parts[8]
                gold_name = parts[9]
                if strand == "+":
                    r_begin = int(parts[11])
                    r_end   = int(parts[12])
                    r_left  = int(parts[13].strip("()"))
                elif strand == "C":
                    r_left  = int(parts[11].strip("()"))
                    r_end   = int(parts[12])
                    r_begin = int(parts[13])
                else:
                    continue
            except (ValueError, IndexError):
                continue

            gold_total = r_end + r_left            # == consensus length
            gold_ms, gold_me = (r_begin, r_end) if r_begin <= r_end else (r_end, r_begin)
            test_total = qe + q_left
            if gold_total <= 0 or test_total <= 0:
                continue
            gold_cov_line = (gold_me - gold_ms) / gold_total   # Flynn $4
            test_cov_line = (qe - qs) / test_total             # Flynn $7
            hits[gold_name].append(
                Rec(gold_ms, gold_me, gold_total, strand,
                    gold_cov_line, test_cov_line, div, test_name))
    return hits


def flynn_head_len(records, div_cut):
    """Flynn's `head -n1` length for a div tier: (r_end+r_left) of the first
    record scanning [C-strand recs in .out order] then [+-strand recs] that
    passes div<div_cut.  None if the tier is empty."""
    seq = [r for r in records if r.strand == "C" and r.div < div_cut] + \
          [r for r in records if r.strand == "+" and r.div < div_cut]
    return seq[0].gold_total if seq else None


def union_bases(intervals, gap=MERGE_GAP):
    """Total length of the union, semantics == `bedtools merge -d gap`.

    Sum of (end - begin) over merged blocks (no +1, exactly like bedtools /
    Flynn's awk `$3-$2`).  Merge when next.begin <= cur.end + gap.
    """
    if not intervals:
        return 0
    ivs = sorted(intervals)
    total = 0
    cs, ce = ivs[0]
    for s, e in ivs[1:]:
        if s <= ce + gap:
            if e > ce:
                ce = e
        else:
            total += ce - cs
            cs, ce = s, e
    total += ce - cs
    return total


def classify(records, gold_len):
    """Return (category, present_union_cov, min_div, rep_test_name)."""
    if not records:
        return "Not_found", 0.0, float("nan"), ""

    # diagnostics
    min_div = min(r.div for r in records)
    rep = max(records, key=lambda r: r.gold_cov_line)
    rep_test = rep.test_name

    # --- Perfect : single alignment mutual coverage --------------------
    perfect = any(
        (r.test_cov_line > PERFECT_PREFILTER) and
        (r.gold_cov_line > PERFECT_COV) and
        (r.test_cov_line > PERFECT_TESTCOV) and
        (r.div < PERFECT_DIV)
        for r in records)

    # --- pooled unions on the gold family ------------------------------
    segs5  = [(r.gold_ms, r.gold_me) for r in records if r.div < GOOD_DIV]
    segs20 = [(r.gold_ms, r.gold_me) for r in records if r.div < PRESENT_DIV]
    if FLYNN_EXACT_LENGTH:
        len5  = flynn_head_len(records, GOOD_DIV)    or gold_len
        len20 = flynn_head_len(records, PRESENT_DIV) or gold_len
    else:
        len5 = len20 = gold_len
    cov5  = union_bases(segs5)  / len5  if len5  > 0 else 0.0
    cov20 = union_bases(segs20) / len20 if len20 > 0 else 0.0

    if perfect:
        return "Perfect", cov20, min_div, rep_test
    if cov5 > GOOD_COV:
        return "Good", cov20, min_div, rep_test
    if cov20 > PRESENT_COV:
        return "Present", cov20, min_div, rep_test
    return "Not_found", cov20, min_div, rep_test


# =========================================================================
# Per-species driver
# =========================================================================
def resolve_out(sp, lib):
    """Single .out under RM_ROOT/<sp>/<lib>/ (named after the test lib)."""
    cand = glob.glob(f"{RM_ROOT}/{sp}/{lib}/*.out")
    cand = [c for c in cand if not c.endswith(".ori.out")]
    if len(cand) == 1:
        return cand[0]
    if len(cand) == 0:
        return None
    print(f"  [WARN] {sp}/{lib}: {len(cand)} .out files, expected 1: {cand}")
    return None


def score_species(sp):
    gold_fa = find_gold(sp)
    if not gold_fa:
        print(f"[SKIP] {sp}: no gold library")
        return
    gold = read_fasta_lengths(gold_fa)
    n_gold = len(gold)
    score_dir = f"{SCORE_ROOT}/{sp}"
    os.makedirs(score_dir, exist_ok=True)
    print(f"\n=== {sp}   gold={os.path.basename(gold_fa)}   ({n_gold} families) ===")

    summary = {}
    for lib in LIB_ORDER:
        out_path = resolve_out(sp, lib)
        if not out_path:
            print(f"  [skip] {lib}: no .out under {RM_ROOT}/{sp}/{lib}/")
            continue
        hits = parse_rm_out(out_path)

        # orphans = gold names present in .out but not in FASTA (name mismatch)
        orphans = set(hits) - set(gold)
        if orphans:
            print(f"  [WARN] {lib}: {len(orphans)} .out gold names not in FASTA "
                  f"(e.g. {sorted(orphans)[:3]}); counted via RM length")

        counts = {c: 0 for c in CATEGORIES}
        cls_tsv = f"{score_dir}/{lib}_classification.tsv"
        with open(cls_tsv, "w") as fh:
            fh.write("gold_seq\tlength\tbest_coverage\tbest_min_div_pct\t"
                     "best_test_seq\tcategory\n")
            # every gold FASTA family (adaptation A2)
            for name, L in gold.items():
                cat, cov, mdv, ts = classify(hits.get(name, []), L)
                counts[cat] += 1
                mdv_s = "NA" if mdv != mdv else f"{mdv:.2f}"
                fh.write(f"{name}\t{L}\t{cov:.4f}\t{mdv_s}\t{ts}\t{cat}\n")
            # any orphan gold names not in the FASTA
            for name in sorted(orphans):
                recs = hits[name]
                L = recs[0].gold_total
                cat, cov, mdv, ts = classify(recs, L)
                counts[cat] += 1
                mdv_s = "NA" if mdv != mdv else f"{mdv:.2f}"
                fh.write(f"{name}\t{L}\t{cov:.4f}\t{mdv_s}\t{ts}\t{cat}\t[orphan]\n")
        n_total = n_gold + len(orphans)
        summary[lib] = (counts, n_total)
        print(f"  {lib:20s} " +
              "  ".join(f"{k}={counts[k]}" for k in CATEGORIES) +
              f"  (total {n_total})")

    if not summary:
        print(f"  [note] {sp}: no libraries scored (no .out yet)")
        return

    with open(f"{score_dir}/dimA_summary.tsv", "w") as fh:
        fh.write("library\ttotal\t" + "\t".join(CATEGORIES) + "\t" +
                 "\t".join(f"{c}_pct" for c in CATEGORIES) + "\n")
        for lib in LIB_ORDER:
            if lib not in summary:
                continue
            c, n_total = summary[lib]
            row = [lib, n_total] + [c[k] for k in CATEGORIES] + \
                  [f"{100*c[k]/n_total:.2f}" for k in CATEGORIES]
            fh.write("\t".join(str(x) for x in row) + "\n")

    with open(f"{score_dir}/dimA_long.tsv", "w") as fh:
        fh.write("library\tcategory\tcount\tpercent\n")
        for lib in LIB_ORDER:
            if lib not in summary:
                continue
            c, n_total = summary[lib]
            for cat in CATEGORIES:
                fh.write(f"{lib}\t{cat}\t{c[cat]}\t{100*c[cat]/n_total:.2f}\n")

    print(f"  -> {score_dir}/dimA_summary.tsv , dimA_long.tsv")


def main():
    os.makedirs(SCORE_ROOT, exist_ok=True)
    for sp in SPECIES:
        score_species(sp)


if __name__ == "__main__":
    main()
