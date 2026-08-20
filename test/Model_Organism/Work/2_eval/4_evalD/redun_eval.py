#!/usr/bin/env python3
"""
Dimension D -- library redundancy via cd-hit-est.
RepLibBuilder benchmarking.

Redundancy = cluster collapse rate under family-level clustering, computed from
the .clstr file (accurate, accounts for sequences cd-hit discards):

    n_clusters  = number of '>Cluster' records in <out>.clstr
    n_clustered = number of member lines (sequences that entered clustering)
    redundancy(%) = (n_clustered - n_clusters) / n_clustered * 100
    n_discarded   = n_input - n_clustered   (e.g. seqs shorter than -l, default 10)

Default mode: identity FIXED at -c 0.80 (Wicker family boundary; under -G 1 this
already implies ~80% coverage of the shorter seq). Coverage (-aS = -aL) swept
0.80 / 0.90 / 0.95. The 0.80 run is the headline (matches RLB Step 2 clustering).
--grid : full 3x3 identity x coverage = 9 settings/lib (supplementary).

LAYOUT (tool-major; the multi-species tree). Method libraries (KEYS are
filesystem-safe = RM output dir names):
  HiTE / EDTA / RM2                   -> <te_lib>/<subdir>/<species>/*.normalized.fa
  the 4 RLB 2x2 variants (repair_cluster / repair_nocluster / norepair_cluster /
  norepair_nocluster)                 -> <te_lib>/<subdir>/<species>/*_<variant>.fa
      e.g. 1_TE_lib/5_repair_cluster/Arabidopsis_thaliana/At_repair_cluster.fa
      NB: variant FASTAs are <Pfx>_<variant>.fa, NOT *.normalized.fa, and sit
      next to a sibling <genome>.fa.out that must NEVER be picked. The glob is
      *_<variant>.fa and exactly 1 match is required (fail loudly else).

Method libraries: HiTE, EDTA, RM2 + the 4 RLB variants (all consensus-level).
Add --with-public to also run the (copy-level) public library; it is flagged
'copy-level' and is NOT comparable to the consensus libraries on this metric.

Normally driven by run_dimD.sh, which passes every path explicitly. To run it
standalone you MUST give --species, e.g.:

  python redun_eval.py --te_lib /path/Work/1_TE_lib \
                       --species Oryza_sativa \
                       --outdir  /path/4_evalD/2_redun/Oryza_sativa/cdhit_out \
                       --summary /path/4_evalD/2_redun/Oryza_sativa/redun_summary.tsv \
                       --threads 16
"""

import argparse
import glob
import os
import shutil
import subprocess
import sys

# Method libraries, in order: 3 de novo tools + the 4 RLB 2x2 variants
# (repair_cluster is RLB-full, the hero). All are consensus-level.
METHODS = ["HiTE", "EDTA", "RM2",
           "repair_cluster", "repair_nocluster",
           "norepair_cluster", "norepair_nocluster"]
PUBLIC = "Public"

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

C_FIXED = 0.80
COV_LEVELS = [0.80, 0.90, 0.95]
C_LEVELS = [0.80, 0.90, 0.95]      # used only in --grid mode


def word_size(c):
    if c >= 0.95:
        return 10
    if c >= 0.90:
        return 8
    if c >= 0.88:
        return 7
    if c >= 0.85:
        return 6
    if c >= 0.80:
        return 5
    return 4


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


def count_headers(path):
    return sum(1 for line in open(path) if line.startswith(">"))


def parse_clstr(path):
    """Return (n_clusters, n_clustered_members) from a cd-hit .clstr file."""
    n_clusters = n_members = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">Cluster"):
                n_clusters += 1
            elif line.strip():
                n_members += 1
    return n_clusters, n_members


def run_cdhit(infile, outfile, c, cov, threads, log_fh):
    n = word_size(c)
    cmd = ["cd-hit-est",
           "-i", infile, "-o", outfile,
           "-c", f"{c:.2f}", "-aS", f"{cov:.2f}", "-aL", f"{cov:.2f}",
           "-n", str(n), "-G", "1", "-r", "1",
           "-d", "0", "-M", "0", "-T", str(threads)]
    log_fh.write("# " + " ".join(cmd) + "\n")
    log_fh.flush()
    res = subprocess.run(cmd, stdout=log_fh, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        sys.exit(f"[ERROR] cd-hit-est failed (rc={res.returncode}) on {infile} "
                 f"c={c} cov={cov}; see log.")
    if not os.path.exists(outfile) or not os.path.exists(outfile + ".clstr"):
        sys.exit(f"[ERROR] cd-hit-est produced no output for {infile} c={c} cov={cov}")


def main():
    ap = argparse.ArgumentParser(description="Library redundancy via cd-hit-est")
    ap.add_argument("--te_lib", default="../../../1_TE_lib",
                    help="tool-major TE_lib root holding 1_Public/2_HiTE/3_EDTA/4_RM2 "
                         "and 5_..8_ RLB variants "
                         "(default: ../../../1_TE_lib; run_dimD.sh overrides this)")
    ap.add_argument("--species", required=True,
                    help="species directory name, e.g. Oryza_sativa")
    ap.add_argument("--outdir", default="cdhit_out")
    ap.add_argument("--summary", default="redun_summary.tsv")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--grid", action="store_true",
                    help="full 3x3 identity x coverage grid (supplementary)")
    ap.add_argument("--with-public", action="store_true",
                    help="also run the copy-level public library (default: off)")
    args = ap.parse_args()

    if shutil.which("cd-hit-est") is None:
        sys.exit("[ERROR] cd-hit-est not found in PATH")

    libs = ([PUBLIC] if args.with_public else []) + METHODS
    os.makedirs(args.outdir, exist_ok=True)
    settings = ([(c, cov) for c in C_LEVELS for cov in COV_LEVELS]
                if args.grid else [(C_FIXED, cov) for cov in COV_LEVELS])

    print(f"[plan] species={args.species}  {len(libs)} libraries x {len(settings)} settings "
          f"= {len(libs) * len(settings)} cd-hit-est runs\n")

    log_path = os.path.join(args.outdir, "cdhit_run.log")
    rows = []
    with open(log_path, "w") as log_fh:
        for tool in libs:
            lib = find_library(args.te_lib, tool, args.species)
            n_in = count_headers(lib)
            ltype = "copy-level" if tool == PUBLIC else "consensus"
            for c, cov in settings:
                tag = f"{tool}_c{int(c*100)}_cov{int(cov*100)}"
                out_fa = os.path.join(args.outdir, tag + ".fa")
                run_cdhit(lib, out_fa, c, cov, args.threads, log_fh)

                n_clu, n_mem = parse_clstr(out_fa + ".clstr")
                # cross-check: clusters in .clstr must equal representatives in .fa
                n_rep = count_headers(out_fa)
                if n_rep != n_clu:
                    sys.exit(f"[ERROR] sanity check failed for {tag}: "
                             f".fa reps={n_rep} != .clstr clusters={n_clu}")
                n_disc = n_in - n_mem
                if n_disc > 0:
                    sys.stderr.write(f"[WARN] {tag}: {n_disc} input seq(s) discarded "
                                     f"by cd-hit (too short for -l); excluded from rate.\n")
                n_red = n_mem - n_clu
                red_pct = 100.0 * n_red / n_mem if n_mem else 0.0
                rows.append([tool, ltype, f"{c:.2f}", f"{cov:.2f}",
                             n_in, n_disc, n_mem, n_clu, n_red, f"{red_pct:.2f}"])
                print(f"[done] {tag:32s} clustered={n_mem:6d} clusters={n_clu:6d} "
                      f"redundancy={red_pct:6.2f}%" +
                      (f"  (+{n_disc} discarded)" if n_disc else ""))

    header = ["Library", "Type", "c_identity", "coverage_aS_aL",
              "N_input", "N_discarded", "N_clustered", "N_clusters",
              "N_redundant", "Redundancy_pct"]
    with open(args.summary, "w") as out:
        out.write("\t".join(header) + "\n")
        for r in rows:
            out.write("\t".join(str(x) for x in r) + "\n")

    print(f"\n[OK] summary -> {os.path.abspath(args.summary)}")
    print(f"[OK] cd-hit outputs + log -> {os.path.abspath(args.outdir)}/")


if __name__ == "__main__":
    main()
