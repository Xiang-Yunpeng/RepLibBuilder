#!/usr/bin/env python3
"""
build_containment.py -- containment feature extraction for the RLB
short-fragment (axis-2) study.

RLB axis-2 = short-fragment noise (esp. EDTA short DNA / MITE calls).  The FP
study (1_FPTE) already produced per-consensus features.  Here we ADD a single
new signal, computed ONLY for SHORT consensus (seq_len < CAP): does each genomic
copy of a short consensus sit *inside* a substantially longer element that some
de-novo tool independently called?  If most copies are contained, the short
consensus is most likely a redundant FRAGMENT of a longer element; if few copies
are contained, it behaves like a real independent short element (e.g. a MITE).

We DO NOT recompute the existing FP features -- we read
  .../3_filter_length/1_FPTE/<name>/<name>.features.tsv
verbatim and append the new columns.

------------------------------------------------------------------------------
CONTAINMENT RECIPE (documented constants below)
------------------------------------------------------------------------------
Compute the new columns ONLY for consensus with seq_len < CAP.

Sources (all READ-ONLY):
  * A short consensus C's own genomic copies = rows of the single RLB-full mask
    (*.fa.out in 1_TE_lib/5_repair_cluster/<name>/) whose col10 == C.
    interval = (chrom=col5, start=col6, end=col7), 1-based inclusive, start<=end.
  * "longer other TE annotations" = ALL rows of the 3 de-novo tool RAW masks
    (the single *.fa.out in each of 1_TE_lib/{2_HiTE,3_EDTA,4_RM2}/<name>/).
    Each row is one annotation A with its OWN span (do NOT merge them).
    interval = (chrom=col5, start=col6, end=col7); name = col10;
    len(A) = end - start + 1.

A copy of C is CONTAINED iff there exists an annotation A (from ANY of the 3
tool masks, with A's name != C -> excludes C's own rows) such that
      overlap(copy, A) >= CONTAIN_OVERLAP_FRAC * len(copy)     (default 0.80)
  AND len(A)          >= CONTAIN_LEN_RATIO   * len(copy)       (default 1.50)
i.e. the copy sits ~inside a substantially longer element some tool called.

Per short consensus C:
  copies_checked        = # copies tested (== copy_number, capped at MAX_COPIES
                          via deterministic stride sampling for the fraction est.)
  n_contained           = # checked copies that are CONTAINED
  contained_frac        = n_contained / copies_checked  (blank if 0 copies)
  n_independent_copies  = copies_checked - n_contained

For seq_len >= CAP these five columns are NA (is_short=False).

------------------------------------------------------------------------------
INTERPRETATION / VERDICT (see README + _summary)
------------------------------------------------------------------------------
High contained_frac  -> the short consensus is a redundant fragment of a longer
element -> a length filter (drop short) is defensible.
Low  contained_frac  -> it has many independent short copies -> real short element
(MITE-like) -> length filter would DISCARD signal.  As in the FP study, length
may turn out NOT to be a clean separating axis; the honest verdict is decided
from the distribution of contained_frac per (software x class), NOT assumed.

------------------------------------------------------------------------------
EFFICIENCY
------------------------------------------------------------------------------
The 3 tool masks are merged into one per-chrom annotation set, sorted by start;
we keep the per-chrom max annotation length.  For a copy [s,e] any overlapping A
must have start in [s - maxlen + 1, e], so we bisect that window and test only
those candidates, stopping at the first qualifying A.

Pure-python; numpy/matplotlib available in the `repeat` env but not required.
Re-runnable / idempotent; inputs are never modified.
"""

import argparse
import glob
import os
import sys
from bisect import bisect_left, bisect_right

# --------------------------------------------------------------------------- #
# Fixed roots
# --------------------------------------------------------------------------- #
WORK = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work"
REPAIR_DIR = os.path.join(WORK, "1_TE_lib", "5_repair_cluster")   # RLB-full mask
TOOL_DIRS = [                                                     # 3 de-novo tools
    os.path.join(WORK, "1_TE_lib", "2_HiTE"),
    os.path.join(WORK, "1_TE_lib", "3_EDTA"),
    os.path.join(WORK, "1_TE_lib", "4_RM2"),
]
FPTE_DIR = os.path.join(WORK, "3_filter_length", "1_FPTE")        # existing features
OUT_ROOT = os.path.join(WORK, "3_filter_length", "2_shortfrag")   # our output

# --------------------------------------------------------------------------- #
# Tunable parameters (user-adjustable; documented above)
# --------------------------------------------------------------------------- #
CAP = 2000                # short-fragment focus: only consensus with seq_len < CAP
CONTAIN_OVERLAP_FRAC = 0.80   # a copy must be >=80% covered by A to be "contained"
CONTAIN_LEN_RATIO = 1.50      # A must be >=1.5x the copy length to count as "longer"
MAX_COPIES = 3000         # cap copies tested per consensus (stride-sample if more)

# --------------------------------------------------------------------------- #
# Species registry (name -> pfx).  pfx kept only for CLI parity with 1_FPTE;
# containment reads the existing features.tsv + globs *.fa.out, so pfx is unused.
# --------------------------------------------------------------------------- #
SPECIES = {
    "Arabidopsis_thaliana": "At",
    "Oryza_sativa": "Os",
    "Drosophila_melanogaster": "Dm",
    "Danio_rerio": "Dr",
    "Zea_mays": "Zm",
}

# Existing feature columns (order must match 1_FPTE/<name>.features.tsv header).
BASE_COLUMNS = [
    "consensus_id", "software", "tag", "seqid", "class", "class_superfam",
    "has_domain", "seq_len", "copy_number", "n_chroms", "total_copy_bp",
    "cds_overlap_bp", "cds_frac", "public_overlap_bp", "public_frac", "fp_pool",
]
NEW_COLUMNS = [
    "is_short", "copies_checked", "n_contained", "contained_frac",
    "n_independent_copies",
]


# --------------------------------------------------------------------------- #
# Glob helper
# --------------------------------------------------------------------------- #
def single_glob(pattern, what):
    hits = sorted(glob.glob(pattern))
    if len(hits) == 0:
        sys.exit("ERROR: no %s found for pattern: %s" % (what, pattern))
    if len(hits) > 1:
        sys.exit("ERROR: expected exactly one %s, found %d: %s"
                 % (what, len(hits), hits))
    return hits[0]


# --------------------------------------------------------------------------- #
# RepeatMasker .out parsing
#   col5 chrom, col6 start, col7 end, col10 name; 1-based inclusive; start<=end.
#   data rows: first whitespace token is an integer (SW score).
# --------------------------------------------------------------------------- #
def iter_out_rows(path):
    with open(path) as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 11:
                continue
            if not parts[0].lstrip("-").isdigit():
                continue
            chrom = parts[4]
            try:
                start = int(parts[5])
                end = int(parts[6])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            yield parts[9], chrom, start, end


def load_copies_for_ids(rlb_out, wanted_ids):
    """consensus_id -> list of (chrom, start, end), only for ids in wanted_ids."""
    groups = {cid: [] for cid in wanted_ids}
    for name, chrom, s, e in iter_out_rows(rlb_out):
        lst = groups.get(name)
        if lst is not None:
            lst.append((chrom, s, e))
    return groups


def load_annotations(tool_outs):
    """
    Merge all rows of the 3 tool masks into a per-chrom sorted annotation set.
    Returns chrom -> (starts[], ends[], names[], maxlen), sorted by start.
    Annotations are NOT merged -- each row keeps its own span.
    """
    per_chrom = {}   # chrom -> list of (start, end, name)
    n_rows = 0
    for path in tool_outs:
        for name, chrom, s, e in iter_out_rows(path):
            per_chrom.setdefault(chrom, []).append((s, e, name))
            n_rows += 1
    ann = {}
    for chrom, rows in per_chrom.items():
        rows.sort(key=lambda r: r[0])          # sort by start
        starts = [r[0] for r in rows]
        ends = [r[1] for r in rows]
        names = [r[2] for r in rows]
        maxlen = 0
        for s, e in zip(starts, ends):
            L = e - s + 1
            if L > maxlen:
                maxlen = L
        ann[chrom] = (starts, ends, names, maxlen)
    return ann, n_rows


# --------------------------------------------------------------------------- #
# Containment test for a single copy
# --------------------------------------------------------------------------- #
def copy_is_contained(chrom, s, e, ann, self_name):
    """
    True iff some annotation A (name != self_name) satisfies:
        overlap(copy, A) >= CONTAIN_OVERLAP_FRAC * len(copy)  AND
        len(A)           >= CONTAIN_LEN_RATIO   * len(copy)
    Uses the bisect window [s - maxlen + 1, e] over annotations sorted by start.
    """
    entry = ann.get(chrom)
    if entry is None:
        return False
    starts, ends, names, maxlen = entry
    if not starts:
        return False
    L = e - s + 1
    need_ov = CONTAIN_OVERLAP_FRAC * L
    need_len = CONTAIN_LEN_RATIO * L
    lo = bisect_left(starts, s - maxlen + 1)   # earliest start that could overlap
    hi = bisect_right(starts, e)               # last start that could overlap (<=e)
    for i in range(lo, hi):
        a_s = starts[i]
        a_e = ends[i]
        if a_e < s:                            # starts before window but ends left of copy
            continue
        if (a_e - a_s + 1) < need_len:         # not substantially longer
            continue
        if names[i] == self_name:              # exclude C's own rows
            continue
        ov = (e if e < a_e else a_e) - (s if s > a_s else a_s) + 1
        if ov >= need_ov:
            return True                        # stop early on first qualifying A
    return False


# --------------------------------------------------------------------------- #
# Deterministic stride sampling of copies when copy_number > MAX_COPIES
# --------------------------------------------------------------------------- #
def sample_copies(copies):
    n = len(copies)
    if n <= MAX_COPIES:
        return copies
    step = n / float(MAX_COPIES)
    idx = [int(i * step) for i in range(MAX_COPIES)]
    return [copies[j] for j in idx]


# --------------------------------------------------------------------------- #
# Read existing 1_FPTE features table
# --------------------------------------------------------------------------- #
def read_features(path):
    """Returns (header_list, list_of_row_dicts) preserving file order."""
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            vals = line.rstrip("\n").split("\t")
            rows.append(dict(zip(header, vals)))
    return header, rows


# --------------------------------------------------------------------------- #
# Main per-species build
# --------------------------------------------------------------------------- #
def build_species(name, outdir):
    feat_tsv = os.path.join(FPTE_DIR, name, "%s.features.tsv" % name)
    if not os.path.exists(feat_tsv):
        sys.exit("ERROR: existing FP features not found: %s" % feat_tsv)
    rlb_out = single_glob(os.path.join(REPAIR_DIR, name, "*.fa.out"), "RLB-full .out")
    tool_outs = [single_glob(os.path.join(d, name, "*.fa.out"),
                             "%s .out" % os.path.basename(d)) for d in TOOL_DIRS]

    sys.stderr.write("[%s] features   : %s\n" % (name, feat_tsv))
    sys.stderr.write("[%s] RLB .out   : %s\n" % (name, rlb_out))
    for p in tool_outs:
        sys.stderr.write("[%s] tool .out  : %s\n" % (name, p))
    sys.stderr.write("[%s] CAP=%d OVERLAP_FRAC=%.2f LEN_RATIO=%.2f MAX_COPIES=%d\n"
                     % (name, CAP, CONTAIN_OVERLAP_FRAC, CONTAIN_LEN_RATIO, MAX_COPIES))

    header, rows = read_features(feat_tsv)
    for c in BASE_COLUMNS:
        if c not in header:
            sys.exit("ERROR: features header missing column %r (got %s)"
                     % (c, header))

    # short consensus ids that need copies from the RLB-full mask
    short_ids = [r["consensus_id"] for r in rows if int(r["seq_len"]) < CAP]
    short_set = set(short_ids)
    sys.stderr.write("[%s] consensus=%d  short(<%d)=%d\n"
                     % (name, len(rows), CAP, len(short_set)))

    copies_by_id = load_copies_for_ids(rlb_out, short_set)
    ann, n_ann = load_annotations(tool_outs)
    sys.stderr.write("[%s] tool annotations loaded: %d rows, %d chroms\n"
                     % (name, n_ann, len(ann)))

    os.makedirs(outdir, exist_ok=True)
    out_tsv = os.path.join(outdir, "%s.sf_features.tsv" % name)

    n_short_withcopies = 0
    with open(out_tsv, "w") as out:
        out.write("\t".join(BASE_COLUMNS + NEW_COLUMNS) + "\n")
        for r in rows:
            base = [r[c] for c in BASE_COLUMNS]
            seq_len = int(r["seq_len"])
            if seq_len >= CAP:
                new = ["False", "NA", "NA", "NA", "NA"]
            else:
                cid = r["consensus_id"]
                copies = sample_copies(copies_by_id.get(cid, []))
                copies_checked = len(copies)
                n_contained = 0
                for chrom, s, e in copies:
                    if copy_is_contained(chrom, s, e, ann, cid):
                        n_contained += 1
                if copies_checked > 0:
                    n_short_withcopies += 1
                    frac = "%.6f" % (n_contained / copies_checked)
                else:
                    frac = "NA"
                n_indep = copies_checked - n_contained
                new = ["True", str(copies_checked), str(n_contained),
                       frac, str(n_indep)]
            out.write("\t".join(base + new) + "\n")

    sys.stderr.write("[%s] wrote %s : %d rows (%d short with >=1 copy)\n"
                     % (name, out_tsv, len(rows), n_short_withcopies))
    return out_tsv


# --------------------------------------------------------------------------- #
# Dir tree + README
# --------------------------------------------------------------------------- #
README_TEXT = """# 3_filter_length/2_shortfrag  --  short-fragment containment features (RLB axis-2)

RLB axis-2 studies short-fragment noise (esp. EDTA short DNA / MITE calls).
This step ADDS a single containment signal on top of the 1_FPTE per-consensus
features, computed ONLY for SHORT consensus (seq_len < CAP): for each genomic
copy of a short consensus, does it sit *inside* a substantially longer element
that some de-novo tool independently annotated?

  * many copies contained  -> the short consensus is a redundant FRAGMENT of a
                              longer element -> a length filter is defensible.
  * few  copies contained  -> it has independent short copies -> a real short
                              element (MITE-like) -> a length filter would
                              DISCARD real signal.

As in the FP study, the honest verdict on whether LENGTH is a usable filtering
axis is read from the distribution of contained_frac per (software x class);
it is NOT assumed.  A recommended MIN length per (software x class) for
`build --filter_length <software>:<class>:min:X` is derived downstream from
these tables (user-adjustable default).

## Layout
```
2_shortfrag/
  build_containment.py       # this generator (re-runnable, read-only inputs)
  README.md                  # this file
  <name>/                    # per-species output dir
    <name>.sf_features.tsv   # 1_FPTE columns + 5 containment columns
  _summary/                  # reserved for cross-species aggregates
```

## Inputs (READ-ONLY)
- existing FP features : Work/3_filter_length/1_FPTE/<name>/<name>.features.tsv
- RLB-full mask .out   : Work/1_TE_lib/5_repair_cluster/<name>/*.fa.out
- tool masks .out      : Work/1_TE_lib/{2_HiTE,3_EDTA,4_RM2}/<name>/*.fa.out
Coordinates on all masks are 1-based inclusive; chrom names match across masks.

## Parameters (constants at top of build_containment.py; user-adjustable)
- CAP                  = %d     # only consensus with seq_len < CAP get containment
- CONTAIN_OVERLAP_FRAC = %.2f   # a copy must be >= this fraction covered by A
- CONTAIN_LEN_RATIO    = %.2f   # A must be >= this multiple of the copy length
- MAX_COPIES           = %d     # cap copies tested per consensus (stride-sampled)

## Containment definition
A copy of consensus C is CONTAINED iff some annotation A from ANY of the 3 tool
masks, with A's name != C (excludes C's own rows), satisfies BOTH:
  overlap(copy, A) >= CONTAIN_OVERLAP_FRAC * len(copy)
  len(A)           >= CONTAIN_LEN_RATIO   * len(copy)
Tool annotations are used per-row (NOT merged) so each element's own span counts.

## Columns of <name>.sf_features.tsv
All 16 columns of 1_FPTE/<name>.features.tsv, verbatim, then:
17 is_short              True iff seq_len < CAP  (else the 4 below are NA)
18 copies_checked        # copies tested (== copy_number, capped at MAX_COPIES)
19 n_contained           # checked copies that are CONTAINED
20 contained_frac        n_contained / copies_checked  (NA if 0 copies)
21 n_independent_copies  copies_checked - n_contained

## Efficiency
The 3 tool masks are merged into one per-chrom annotation set sorted by start,
with the per-chrom max annotation length cached.  For a copy [s,e] any
overlapping A has start in [s - maxlen + 1, e]; we bisect that window and test
only those candidates, stopping at the first qualifying A.

## Regenerate
```
source ~/anaconda3/etc/profile.d/conda.sh && conda activate repeat
python3 build_containment.py --species Arabidopsis_thaliana
# or:
python3 build_containment.py --name <name>
```
""" % (CAP, CONTAIN_OVERLAP_FRAC, CONTAIN_LEN_RATIO, MAX_COPIES)


def ensure_tree():
    os.makedirs(OUT_ROOT, exist_ok=True)
    os.makedirs(os.path.join(OUT_ROOT, "_summary"), exist_ok=True)
    for name in SPECIES:
        os.makedirs(os.path.join(OUT_ROOT, name), exist_ok=True)
    with open(os.path.join(OUT_ROOT, "README.md"), "w") as fh:
        fh.write(README_TEXT)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(
        description="Build per-consensus short-fragment containment features.")
    ap.add_argument("--species", help="registry key; sets --name default")
    ap.add_argument("--name", help="species dir name (e.g. Arabidopsis_thaliana)")
    ap.add_argument("--pfx", help="consensus prefix (accepted for CLI parity; unused)")
    ap.add_argument("--outdir", help="output dir (default: 2_shortfrag/<name>)")
    ap.add_argument("--no-tree", action="store_true",
                    help="skip dir-tree/README creation")
    args = ap.parse_args()

    if not args.no_tree:
        ensure_tree()

    name = args.name or args.species
    if not name:
        sys.exit("ERROR: need --species OR --name")
    if args.species and args.species not in SPECIES:
        sys.exit("ERROR: unknown --species %s (known: %s)"
                 % (args.species, ", ".join(sorted(SPECIES))))

    outdir = args.outdir or os.path.join(OUT_ROOT, name)
    build_species(name, outdir)


if __name__ == "__main__":
    main()
