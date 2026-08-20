#!/usr/bin/env python3
"""
Dimension D (library efficiency) -- basic statistics.
RepLibBuilder benchmarking.

Per TE library it reports:
  1. Sequence count
  2. Total bases (bp and Mb)
  3. Unknown sequence count + percentage (by seq count; also by bp)
  4. Genome coverage (read from <species>.cover.txt)
  +  Coverage efficiency = genome coverage(%) / library size(Mb)   [derived]

Unknown rule (per spec): take the CLASS-level token, i.e. the part after the
first '#' and before the first '/'. It is "Unknown" only if that token equals
one of UNKNOWN_LABELS (case-insensitive).
  '#Unknown'          -> class 'Unknown'  -> Unknown
  '#Unknown/Unknown'  -> class 'Unknown'  -> Unknown
  '#LTR/Unknown'      -> class 'LTR'      -> NOT Unknown

LAYOUT (tool-major; the multi-species tree). Reported libraries (KEYS are
filesystem-safe = RM output dir names; the two figures relabel on the x-axis):
  Public / HiTE / EDTA / RM2          -> <te_lib>/<subdir>/<species>/*.normalized.fa
  the 4 RLB 2x2 variants (repair_cluster / repair_nocluster / norepair_cluster /
  norepair_nocluster)                 -> <te_lib>/<subdir>/<species>/*_<variant>.fa
      e.g. 1_TE_lib/5_repair_cluster/Arabidopsis_thaliana/At_repair_cluster.fa
      NB: the variant FASTAs are named <Pfx>_<variant>.fa, NOT *.normalized.fa,
      and sit next to a sibling <genome>.fa.out that must NEVER be picked. The
      glob is *_<variant>.fa and exactly 1 match is required (fail loudly else).

  coverage  : a single <species>.cover.txt  (cols: name  masked_bp  genome_pct)
  output    : <species>.inform.tsv

COVERAGE CAVEAT: <species>.cover.txt currently holds rows for Public/HiTE/EDTA/RM2
only (per-library genome masking of the de novo + gold libs). The 4 RLB variants
have NO coverage row yet, so their Genome_cov_pct / Cov_efficiency degrade to NA
(a loud [WARN] per variant) rather than crashing. To fill them in, mask the
genome with each variant library and append its <key> row to <species>.cover.txt.

Normally driven by run_dimD.sh, which passes every path explicitly. To run it
standalone you MUST give --species, e.g.:

  python dimD_inform.py --te_lib /path/Work/1_TE_lib \
                        --species Oryza_sativa \
                        --coverage /path/4_evalD/1_inform/Oryza_sativa.cover.txt \
                        --out      /path/4_evalD/1_inform/Oryza_sativa.inform.tsv
"""

import argparse
import glob
import os
import sys

# Libraries to report, in order. Public is the gold standard -> listed first as
# the reference/ceiling; the 3 de novo tools and the 4 RLB 2x2 variants follow.
# KEYS are filesystem-safe (= RM output dir names); the two plot scripts relabel
# them on the x-axis only (DISPLAY.get(key, key)) and never change these keys.
LIB_ORDER = ["Public", "HiTE", "EDTA", "RM2",
             "repair_cluster", "repair_nocluster",
             "norepair_cluster", "norepair_nocluster"]

# tool key -> (subdir under 1_TE_lib, filename glob within <subdir>/<species>/).
# de novo + gold are consensus/*.normalized.fa; the 4 RLB variants are named
# <Pfx>_<variant>.fa (e.g. At_repair_cluster.fa) and MUST use *_<variant>.fa so
# the sibling <genome>.fa.out is never matched.
LIB_SPEC = {
    "Public":             ("1_Public",             "*.normalized.fa"),
    "HiTE":               ("2_HiTE",               "*.normalized.fa"),
    "EDTA":               ("3_EDTA",               "*.normalized.fa"),
    "RM2":                ("4_RM2",                "*.normalized.fa"),
    "repair_cluster":     ("5_repair_cluster",     "*_repair_cluster.fa"),
    "repair_nocluster":   ("6_repair_nocluster",   "*_repair_nocluster.fa"),
    "norepair_cluster":   ("7_norepair_cluster",   "*_norepair_cluster.fa"),
    "norepair_nocluster": ("8_norepair_nocluster", "*_norepair_nocluster.fa"),
}

# The 4 RLB variants: their glob must resolve to EXACTLY one *_<variant>.fa.
VARIANT_KEYS = {"repair_cluster", "repair_nocluster",
                "norepair_cluster", "norepair_nocluster"}

# Class-level tokens (case-insensitive) that count as "Unknown".
# Add "unclassified" here if you decide to fold it in (the plan mentions
# "Unknown / Unclassified"); the spec given used Unknown only.
UNKNOWN_LABELS = {"unknown"}


def find_library(te_lib_dir, tool, species):
    subdir, pattern = LIB_SPEC[tool]
    sp_dir = os.path.join(te_lib_dir, subdir, species)
    hits = sorted(glob.glob(os.path.join(sp_dir, pattern)))
    if not hits:
        sys.exit(f"[ERROR] no {pattern} under {sp_dir}")
    if len(hits) > 1:
        # The 4 variant globs must match exactly one file; a de novo dir with
        # >1 normalized FASTA is tolerated (warn + first) to preserve the
        # original engine's behaviour.
        if tool in VARIANT_KEYS:
            sys.exit(f"[ERROR] {tool}: expected exactly 1 '{pattern}' in {sp_dir}, "
                     f"found {len(hits)}: {[os.path.basename(h) for h in hits]}")
        sys.stderr.write(f"[WARN] multiple {pattern} in {subdir}/{species}; "
                         f"using {hits[0]}\n")
    return hits[0]


def class_of(header_line):
    """Class-level token from a FASTA header line, or None if no '#'."""
    name = header_line[1:].split()[0]          # drop '>' and any description
    if "#" not in name:
        return None
    cls_full = name.split("#", 1)[1]           # Class  or  Class/Subclass
    return cls_full.split("/", 1)[0]           # Class only


def scan_fasta(path):
    n_seq = n_unknown = total_bp = unknown_bp = no_class = 0
    cur_len = 0
    cur_unknown = False
    have_rec = False
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if have_rec:                   # commit previous record
                    total_bp += cur_len
                    if cur_unknown:
                        unknown_bp += cur_len
                n_seq += 1
                cls = class_of(line.rstrip("\n"))
                if cls is None:
                    no_class += 1
                    cur_unknown = False
                else:
                    cur_unknown = cls.lower() in UNKNOWN_LABELS
                if cur_unknown:
                    n_unknown += 1
                cur_len = 0
                have_rec = True
            else:
                cur_len += len(line.strip())
        if have_rec:                           # commit last record
            total_bp += cur_len
            if cur_unknown:
                unknown_bp += cur_len
    if no_class:
        sys.stderr.write(
            f"[WARN] {os.path.basename(path)}: {no_class} header(s) without '#classification'\n"
        )
    return n_seq, total_bp, n_unknown, unknown_bp


def read_coverage(path):
    cov = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            p = line.split()
            cov[p[0]] = (int(p[1]), float(p[2]))   # name -> (masked_bp, genome_pct)
    return cov


def main():
    ap = argparse.ArgumentParser(description="Dimension D basic stats")
    ap.add_argument("--te_lib", default="../../../1_TE_lib",
                    help="tool-major TE_lib root holding 1_Public/2_HiTE/3_EDTA/4_RM2 "
                         "and 5_..8_ RLB variants "
                         "(default: ../../../1_TE_lib; run_dimD.sh overrides this)")
    ap.add_argument("--species", required=True,
                    help="species directory name, e.g. Oryza_sativa")
    ap.add_argument("--coverage", default="coverage.txt",
                    help="<species>.cover.txt: name<TAB>masked_bp<TAB>genome_pct")
    ap.add_argument("--out", default="dimD_inform_summary.tsv",
                    help="output TSV (default: dimD_inform_summary.tsv)")
    args = ap.parse_args()

    cov = read_coverage(args.coverage)

    header = ["Library", "Seq_count", "Total_bp", "Total_Mb",
              "Unknown_count", "Unknown_pct", "Unknown_bp_pct",
              "Genome_masked_bp", "Genome_cov_pct", "Cov_efficiency"]
    rows = []
    for tool in LIB_ORDER:
        lib = find_library(args.te_lib, tool, args.species)
        n_seq, total_bp, n_unk, unk_bp = scan_fasta(lib)
        total_mb = total_bp / 1e6
        unk_pct = 100.0 * n_unk / n_seq if n_seq else 0.0
        unk_bp_pct = 100.0 * unk_bp / total_bp if total_bp else 0.0
        if tool in cov:
            masked_bp, gpct = cov[tool]
            eff = gpct / total_mb if total_mb else 0.0
            masked_s, gpct_s, eff_s = str(masked_bp), f"{gpct:.2f}", f"{eff:.4f}"
        else:
            # Expected for the 4 RLB variants until their genome coverage is
            # computed (see COVERAGE CAVEAT in the module docstring). Degrade to
            # NA rather than crash; the plots render an explicit 'NA', not a bar.
            sys.stderr.write(f"[WARN] '{tool}' not in {args.coverage}; coverage = NA "
                             f"(mask the genome with this lib to fill it in)\n")
            masked_s = gpct_s = eff_s = "NA"
        rows.append([tool, n_seq, total_bp, f"{total_mb:.2f}",
                     n_unk, f"{unk_pct:.2f}", f"{unk_bp_pct:.2f}",
                     masked_s, gpct_s, eff_s])

    with open(args.out, "w") as out:
        out.write("\t".join(header) + "\n")
        for r in rows:
            out.write("\t".join(str(x) for x in r) + "\n")

    # Pretty print to stdout
    widths = [max(len(str(r[i])) for r in ([header] + rows)) for i in range(len(header))]
    line = lambda r: "  ".join(str(r[i]).ljust(widths[i]) for i in range(len(header)))
    print(line(header))
    print("  ".join("-" * w for w in widths))
    for r in rows:
        print(line(r))
    print(f"\n[OK] written -> {os.path.abspath(args.out)}")


if __name__ == "__main__":
    main()
