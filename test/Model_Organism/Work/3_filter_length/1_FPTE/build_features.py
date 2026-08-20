#!/usr/bin/env python3
"""
build_features.py  --  FP-evaluation feature extraction for the RLB length-threshold study.

For a given model organism, emit one row per RLB-full consensus with the features
needed to reason about false-positive (FP) TE families:

  consensus_id, software, tag, seqid, class, class_superfam, has_domain, seq_len,
  copy_number, n_chroms, total_copy_bp,
  cds_overlap_bp, cds_frac, public_overlap_bp, public_frac, fp_pool

Data sources (all READ-ONLY), per species <name> with prefix <pfx>:
  RLB-full consensus FASTA : .../1_TE_lib/5_repair_cluster/<name>/<pfx>_repair_cluster.fa
  RLB-full genome mask .out: the single *.fa.out in .../1_TE_lib/5_repair_cluster/<name>/
  Public genome mask .out  : the single *.fa.out in .../1_TE_lib/1_Public/<name>/
  GFF (CDS)                : given per species (--gff) or normalized default.

Output (WRITE): .../3_filter_length/1_FPTE/<name>/<name>.features.tsv

Pure-python; no bedtools / pandas / numpy required.  Re-runnable / idempotent.
"""

import argparse
import glob
import os
import sys
from bisect import bisect_right

# --------------------------------------------------------------------------- #
# Fixed roots
# --------------------------------------------------------------------------- #
WORK = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism/Work"
MODEL = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/test/Model_Organism"
REPAIR_DIR = os.path.join(WORK, "1_TE_lib", "5_repair_cluster")
PUBLIC_DIR = os.path.join(WORK, "1_TE_lib", "1_Public")
OUT_ROOT = os.path.join(WORK, "3_filter_length", "1_FPTE")

# --------------------------------------------------------------------------- #
# Species registry: name -> (pfx, default_gff)
# GFF can always be overridden with --gff.
# --------------------------------------------------------------------------- #
SPECIES = {
    "Arabidopsis_thaliana": ("At", os.path.join(MODEL, "Arabidopsis_thaliana", "1_Genome", "normalized", "Arabidopsis_thaliana.gff")),
    "Oryza_sativa":         ("Os", os.path.join(MODEL, "Oryza_sativa", "1_Genome", "normalized", "Oryza_sativa.gff")),
    "Drosophila_melanogaster": ("Dm", os.path.join(MODEL, "Drosophila_melanogaster", "1_Genome", "normalized", "Drosophila_melanogaster.gff")),
    "Danio_rerio":          ("Dr", os.path.join(MODEL, "Danio_rerio", "1_Genome", "normalized", "Danio_rerio.gff")),
    "Zea_mays":             ("Zm", os.path.join(MODEL, "Zea_mays", "1_Genome", "normalized", "Zea_mays.gff")),
}

# KNOWN tag set. Order longest-first so multi-token tags (Suspected_FP) win.
KNOWN_TAGS = ["Suspected_FP", "Confirmed", "Corrected", "Recovered", "Exempted", "Unverified"]
KNOWN_TAGS_SORTED = sorted(KNOWN_TAGS, key=len, reverse=True)
DOMAIN_TAGS = {"Confirmed", "Corrected", "Recovered"}
SOFTWARE_PREFIXES = ("EDTA", "HiTE", "RM2")

P1_CLASSES = {"LTR", "LINE", "DNA", "RC", "PLE"}
P2_CLASSES = {"Unknown", ""}


# --------------------------------------------------------------------------- #
# Header parsing
# --------------------------------------------------------------------------- #
def parse_header(consensus_id):
    """
    consensus_id = full string before '#' (== .out col10).
    Returns (software, tag, seqid, class, class_superfam) using ONLY the id part.
    class/class_superfam are filled by the caller from the '#...' remainder.
    Here we only split software/tag/seqid off consensus_id.
    """
    rest = consensus_id
    software = ""
    for sw in SOFTWARE_PREFIXES:
        if rest.startswith(sw + "_"):
            software = sw
            rest = rest[len(sw) + 1:]
            break
    tag = ""
    seqid = rest
    for t in KNOWN_TAGS_SORTED:
        if rest == t:
            tag = t
            seqid = ""
            break
        if rest.startswith(t + "_"):
            tag = t
            seqid = rest[len(t) + 1:]
            break
    return software, tag, seqid


def parse_class(class_superfam):
    """class = part before '/'.  Unknown/'' handled naturally by split."""
    cs = class_superfam.strip()
    cls = cs.split("/", 1)[0] if cs else ""
    return cls


def fp_pool_of(has_domain, cls):
    if has_domain:
        return "none"
    if cls in P1_CLASSES:
        return "P1"
    if cls in P2_CLASSES:
        return "P2"
    return "none"


# --------------------------------------------------------------------------- #
# FASTA
# --------------------------------------------------------------------------- #
def read_fasta(path):
    """
    Yields (consensus_id, class_superfam, seq_len) in file order.
    consensus_id = header up to '#'; class_superfam = after '#' (may be empty).
    Header may contain trailing whitespace / description -> take first token.
    """
    records = []
    header = None
    length = 0

    def flush():
        if header is not None:
            first = header.split()[0] if header.split() else header
            if "#" in first:
                cid, cs = first.split("#", 1)
            else:
                cid, cs = first, ""
            records.append((cid, cs, length))

    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                flush()
                header = line[1:].rstrip("\n")
                length = 0
            else:
                length += len(line.strip())
        flush()
    return records


# --------------------------------------------------------------------------- #
# RepeatMasker .out
# --------------------------------------------------------------------------- #
def iter_out_rows(path):
    """
    Yields (consensus_id=col10, chrom=col5, start=col6, end=col7) for each data row.
    Data rows: first whitespace token is an integer (SW score). Header/blank skipped.
    col6 < col7 always; 1-based inclusive.
    """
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
            cid = parts[9]
            if start > end:
                start, end = end, start
            yield cid, chrom, start, end


def group_out_by_consensus(path):
    """consensus_id -> list of (chrom, start, end)."""
    groups = {}
    for cid, chrom, s, e in iter_out_rows(path):
        groups.setdefault(cid, []).append((chrom, s, e))
    return groups


# --------------------------------------------------------------------------- #
# Interval sets (per chrom): sort + merge, then bisect overlap
# --------------------------------------------------------------------------- #
def build_merged_by_chrom(intervals_by_chrom):
    """
    intervals_by_chrom: chrom -> list of (start, end) (1-based inclusive).
    Returns chrom -> (starts_list, ends_list) of merged non-overlapping intervals,
    both sorted ascending (ends monotonic too, since non-overlapping).
    """
    merged = {}
    for chrom, ivs in intervals_by_chrom.items():
        ivs.sort()
        m_starts = []
        m_ends = []
        cs = ce = None
        for s, e in ivs:
            if cs is None:
                cs, ce = s, e
            elif s <= ce:            # overlap (or shared endpoint) -> extend
                if e > ce:
                    ce = e
            elif s == ce + 1:        # adjacent -> extend (no bp change, keeps set tidy)
                if e > ce:
                    ce = e
            else:
                m_starts.append(cs)
                m_ends.append(ce)
                cs, ce = s, e
        if cs is not None:
            m_starts.append(cs)
            m_ends.append(ce)
        merged[chrom] = (m_starts, m_ends)
    return merged


def overlap_bp(chrom, s, e, merged):
    """Total bp of [s,e] (1-based inclusive) covered by merged[chrom]."""
    if chrom not in merged:
        return 0
    starts, ends = merged[chrom]
    if not starts:
        return 0
    # intervals with start <= e are candidates; overlapping ones are a suffix
    idx = bisect_right(starts, e)  # count of intervals with start <= e
    total = 0
    i = idx - 1
    while i >= 0:
        a = starts[i]
        b = ends[i]
        if b < s:
            break  # ends are monotonic ascending -> all earlier also end before s
        lo = s if s > a else a
        hi = e if e < b else b
        if hi >= lo:
            total += hi - lo + 1
        i -= 1
    return total


# --------------------------------------------------------------------------- #
# CDS & Public interval sets
# --------------------------------------------------------------------------- #
def load_cds_intervals(gff_path):
    by_chrom = {}
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            if f[2] != "CDS":
                continue
            try:
                s = int(f[3]); e = int(f[4])
            except ValueError:
                continue
            if s > e:
                s, e = e, s
            by_chrom.setdefault(f[0], []).append((s, e))
    return by_chrom


def load_public_intervals(public_out_path):
    by_chrom = {}
    for _cid, chrom, s, e in iter_out_rows(public_out_path):
        by_chrom.setdefault(chrom, []).append((s, e))
    return by_chrom


# --------------------------------------------------------------------------- #
# Glob helpers
# --------------------------------------------------------------------------- #
def single_glob(pattern, what):
    hits = sorted(glob.glob(pattern))
    if len(hits) == 0:
        sys.exit("ERROR: no %s found for pattern: %s" % (what, pattern))
    if len(hits) > 1:
        sys.exit("ERROR: expected exactly one %s, found %d: %s" % (what, len(hits), hits))
    return hits[0]


# --------------------------------------------------------------------------- #
# Main per-species build
# --------------------------------------------------------------------------- #
COLUMNS = [
    "consensus_id", "software", "tag", "seqid", "class", "class_superfam",
    "has_domain", "seq_len", "copy_number", "n_chroms", "total_copy_bp",
    "cds_overlap_bp", "cds_frac", "public_overlap_bp", "public_frac", "fp_pool",
]


def build_species(name, pfx, gff, outdir):
    sp_repair = os.path.join(REPAIR_DIR, name)
    fasta = os.path.join(sp_repair, "%s_repair_cluster.fa" % pfx)
    if not os.path.exists(fasta):
        sys.exit("ERROR: consensus FASTA not found: %s" % fasta)
    rlb_out = single_glob(os.path.join(sp_repair, "*.fa.out"), "RLB-full .out")
    public_out = single_glob(os.path.join(PUBLIC_DIR, name, "*.fa.out"), "Public .out")
    if not os.path.exists(gff):
        sys.exit("ERROR: GFF not found: %s" % gff)

    sys.stderr.write("[%s] FASTA      : %s\n" % (name, fasta))
    sys.stderr.write("[%s] RLB .out   : %s\n" % (name, rlb_out))
    sys.stderr.write("[%s] Public .out: %s\n" % (name, public_out))
    sys.stderr.write("[%s] GFF        : %s\n" % (name, gff))

    records = read_fasta(fasta)
    groups = group_out_by_consensus(rlb_out)

    merged_cds = build_merged_by_chrom(load_cds_intervals(gff))
    merged_pub = build_merged_by_chrom(load_public_intervals(public_out))

    os.makedirs(outdir, exist_ok=True)
    out_tsv = os.path.join(outdir, "%s.features.tsv" % name)

    n_total = 0
    n_zero = 0
    n_p1 = 0
    n_p2 = 0
    n_has_domain = 0

    with open(out_tsv, "w") as out:
        out.write("\t".join(COLUMNS) + "\n")
        for cid, class_superfam, seq_len in records:
            n_total += 1
            software, tag, seqid = parse_header(cid)
            cls = parse_class(class_superfam)
            has_domain = tag in DOMAIN_TAGS
            if has_domain:
                n_has_domain += 1
            pool = fp_pool_of(has_domain, cls)
            if pool == "P1":
                n_p1 += 1
            elif pool == "P2":
                n_p2 += 1

            copies = groups.get(cid, [])
            copy_number = len(copies)
            if copy_number == 0:
                n_zero += 1
            chroms = set()
            total_copy_bp = 0
            cds_ov = 0
            pub_ov = 0
            for chrom, s, e in copies:
                chroms.add(chrom)
                total_copy_bp += e - s + 1
                cds_ov += overlap_bp(chrom, s, e, merged_cds)
                pub_ov += overlap_bp(chrom, s, e, merged_pub)
            n_chroms = len(chroms)
            cds_frac = (cds_ov / total_copy_bp) if total_copy_bp else 0.0
            pub_frac = (pub_ov / total_copy_bp) if total_copy_bp else 0.0

            out.write("\t".join([
                cid, software, tag, seqid, cls, class_superfam,
                "True" if has_domain else "False",
                str(seq_len), str(copy_number), str(n_chroms), str(total_copy_bp),
                str(cds_ov), "%.6f" % cds_frac,
                str(pub_ov), "%.6f" % pub_frac,
                pool,
            ]) + "\n")

    sys.stderr.write(
        "[%s] wrote %s : %d consensus, %d zero-copy, has_domain=%d, P1=%d, P2=%d\n"
        % (name, out_tsv, n_total, n_zero, n_has_domain, n_p1, n_p2))
    return out_tsv


# --------------------------------------------------------------------------- #
# Dir tree + README
# --------------------------------------------------------------------------- #
README_TEXT = """# 3_filter_length/1_FPTE  --  FP-TE feature tables

Per-consensus feature tables for the RLB length-threshold / false-positive (FP) study.
Each RLB-full consensus (from 5_repair_cluster) gets one row of evidence used to
decide whether it is a plausible FP that a length threshold could remove.

## Layout
```
1_FPTE/
  build_features.py         # this generator (re-runnable, read-only inputs)
  README.md                 # this file
  <name>/                   # per-species output dir
    <name>.features.tsv     # one row per consensus (header below)
  _summary/                 # reserved for cross-species aggregates
```

## Inputs (READ-ONLY)
- consensus FASTA : Work/1_TE_lib/5_repair_cluster/<name>/<pfx>_repair_cluster.fa
- RLB-full .out   : Work/1_TE_lib/5_repair_cluster/<name>/*.fa.out
- Public .out     : Work/1_TE_lib/1_Public/<name>/*.fa.out   (same genome coords)
- GFF (CDS)       : per-species normalized GFF (or --gff)

## Columns of <name>.features.tsv
1  consensus_id     header string before '#'  (== .out col10)
2  software         EDTA | HiTE | RM2
3  tag              Confirmed|Corrected|Recovered|Exempted|Suspected_FP|Unverified
4  seqid            remainder of the id after software+tag
5  class            class before '/'  (Unknown/'' collapse to Unknown/'')
6  class_superfam   full string after '#'
7  has_domain       True iff tag in {Confirmed,Corrected,Recovered} (authoritative)
8  seq_len          consensus sequence length (bp)
9  copy_number      # RLB-full .out rows with col10==consensus_id (0 allowed)
10 n_chroms         # distinct query chromosomes among those rows
11 total_copy_bp    sum of genomic copy lengths (end-start+1)
12 cds_overlap_bp   bp of copies overlapping the merged CDS union
13 cds_frac         cds_overlap_bp / total_copy_bp  (0 if total_copy_bp==0)
14 public_overlap_bp bp of copies overlapping merged Public-mask union
15 public_frac      public_overlap_bp / total_copy_bp (0 if 0)
16 fp_pool          P1 = no-domain & class in {LTR,LINE,DNA,RC,PLE}
                    P2 = no-domain & class in {Unknown,''}
                    none = otherwise

## Conventions
- Coordinates are 1-based inclusive on both .out and GFF.
- Overlap is against the per-chrom MERGED (union) interval set; pure-python
  sort+merge then bisect sweep (no bedtools).
- C-strand .out rows: cols 5/6/7/10 are stable; parsed identically.

## Regenerate
```
conda activate repeat
python3 build_features.py --species Arabidopsis_thaliana
# or:
python3 build_features.py --name <name> --pfx <pfx> --gff <gff>
```
"""


def ensure_tree():
    os.makedirs(OUT_ROOT, exist_ok=True)
    os.makedirs(os.path.join(OUT_ROOT, "_summary"), exist_ok=True)
    for name in SPECIES:
        os.makedirs(os.path.join(OUT_ROOT, name), exist_ok=True)
    readme = os.path.join(OUT_ROOT, "README.md")
    with open(readme, "w") as fh:
        fh.write(README_TEXT)


# --------------------------------------------------------------------------- #
# CLI
# --------------------------------------------------------------------------- #
def main():
    ap = argparse.ArgumentParser(description="Build per-consensus FP-TE feature table.")
    ap.add_argument("--species", help="registry key; sets --name/--pfx/--gff defaults")
    ap.add_argument("--name", help="species dir name (e.g. Arabidopsis_thaliana)")
    ap.add_argument("--pfx", help="consensus prefix (e.g. At)")
    ap.add_argument("--gff", help="GFF with CDS lines (overrides default)")
    ap.add_argument("--outdir", help="output dir (default: 1_FPTE/<name>)")
    ap.add_argument("--no-tree", action="store_true", help="skip dir-tree/README creation")
    args = ap.parse_args()

    if not args.no_tree:
        ensure_tree()

    name = args.name
    pfx = args.pfx
    gff = args.gff
    if args.species:
        if args.species not in SPECIES:
            sys.exit("ERROR: unknown --species %s (known: %s)"
                     % (args.species, ", ".join(sorted(SPECIES))))
        d_pfx, d_gff = SPECIES[args.species]
        name = name or args.species
        pfx = pfx or d_pfx
        gff = gff or d_gff
    elif name and name in SPECIES:
        d_pfx, d_gff = SPECIES[name]
        pfx = pfx or d_pfx
        gff = gff or d_gff

    if not (name and pfx and gff):
        sys.exit("ERROR: need --species OR (--name --pfx --gff). Got "
                 "name=%s pfx=%s gff=%s" % (name, pfx, gff))

    outdir = args.outdir or os.path.join(OUT_ROOT, name)
    build_species(name, pfx, gff, outdir)


if __name__ == "__main__":
    main()
