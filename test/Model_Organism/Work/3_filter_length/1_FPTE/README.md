# 3_filter_length/1_FPTE  --  FP-TE feature tables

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
