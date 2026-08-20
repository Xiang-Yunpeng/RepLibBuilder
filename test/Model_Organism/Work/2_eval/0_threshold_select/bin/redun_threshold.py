#!/usr/bin/env python3
"""Dimension D — in-library redundancy via cd-hit-est. The parameters are exactly the same as in ../../4_evalD/redun_eval.py:
  c fixed at 0.80, aS=aL swept over 0.80/0.90/0.95, -G 1 -r 1 -d 0 -M 0.
  redundancy(%) = (n_clustered - n_clusters)/n_clustered * 100  (computed from the .clstr file)
Reads a manifest (species\tlabel\tcategory\tfasta). Idempotent: if the .clstr for a given (library, setting) already exists, cd-hit is skipped.
Writes the summary redun_all.tsv; the cd-hit products of each library go to 2_redun/<species>/cdhit_out/.
"""
import argparse, os, subprocess, sys

C_FIXED = 0.80
COV_LEVELS = [0.80, 0.90, 0.95]


def word_size(c):
    if c >= 0.95: return 10
    if c >= 0.90: return 8
    if c >= 0.88: return 7
    if c >= 0.85: return 6
    if c >= 0.80: return 5
    return 4


def count_headers(path):
    return sum(1 for line in open(path) if line.startswith(">"))


def parse_clstr(path):
    n_clusters = n_members = 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">Cluster"): n_clusters += 1
            elif line.strip(): n_members += 1
    return n_clusters, n_members


def run_cdhit(infile, outfile, c, cov, threads, log_fh):
    if os.path.exists(outfile) and os.path.exists(outfile + ".clstr"):
        log_fh.write(f"# skip (exists): {outfile}\n"); return
    n = word_size(c)
    cmd = ["cd-hit-est", "-i", infile, "-o", outfile,
           "-c", f"{c:.2f}", "-aS", f"{cov:.2f}", "-aL", f"{cov:.2f}",
           "-n", str(n), "-G", "1", "-r", "1", "-d", "0", "-M", "0", "-T", str(threads)]
    log_fh.write("# " + " ".join(cmd) + "\n"); log_fh.flush()
    res = subprocess.run(cmd, stdout=log_fh, stderr=subprocess.STDOUT)
    if res.returncode != 0:
        sys.exit(f"[ERROR] cd-hit-est failed (rc={res.returncode}) {infile} c={c} cov={cov}")
    if not (os.path.exists(outfile) and os.path.exists(outfile + ".clstr")):
        sys.exit(f"[ERROR] cd-hit-est produced no output {infile} c={c} cov={cov}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--redun_root", required=True, help="2_redun root directory")
    ap.add_argument("--out", required=True, help="summary redun_all.tsv")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    items = []
    with open(args.manifest) as mf:
        next(mf)
        for line in mf:
            line = line.rstrip("\n")
            if not line: continue
            sp, label, cat, fasta = line.split("\t")
            if os.path.isfile(fasta): items.append((sp, label, cat, fasta))
            else: sys.stderr.write(f"[WARN] file missing, skipping: {fasta}\n")

    header = ["species", "label", "category", "c_identity", "coverage_aS_aL",
              "N_input", "N_discarded", "N_clustered", "N_clusters",
              "N_redundant", "Redundancy_pct"]
    rows = []
    for sp, label, cat, fasta in items:
        outdir = os.path.join(args.redun_root, sp, "cdhit_out"); os.makedirs(outdir, exist_ok=True)
        n_in = count_headers(fasta)
        log_path = os.path.join(outdir, f"{label}.cdhit.log")
        with open(log_path, "w") as log_fh:
            for cov in COV_LEVELS:
                tag = f"{label}_c{int(C_FIXED*100)}_cov{int(cov*100)}"
                out_fa = os.path.join(outdir, tag + ".fa")
                run_cdhit(fasta, out_fa, C_FIXED, cov, args.threads, log_fh)
                n_clu, n_mem = parse_clstr(out_fa + ".clstr")
                n_rep = count_headers(out_fa)
                if n_rep != n_clu:
                    sys.exit(f"[ERROR] {sp}/{tag} self-check failed: .fa reps={n_rep} != clusters={n_clu}")
                n_disc = n_in - n_mem
                n_red = n_mem - n_clu
                red_pct = 100.0 * n_red / n_mem if n_mem else 0.0
                rows.append([sp, label, cat, f"{C_FIXED:.2f}", f"{cov:.2f}",
                             n_in, n_disc, n_mem, n_clu, n_red, f"{red_pct:.2f}"])
                print(f"  {sp:22s} {tag:26s} clustered={n_mem:6d} clusters={n_clu:6d} redun={red_pct:6.2f}%"
                      + (f" (+{n_disc} discarded)" if n_disc else ""))
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as out:
        out.write("\t".join(header) + "\n")
        for r in rows: out.write("\t".join(str(x) for x in r) + "\n")
    print(f"[OK] redun -> {args.out}  ({len(rows)} rows)")


if __name__ == "__main__":
    main()
