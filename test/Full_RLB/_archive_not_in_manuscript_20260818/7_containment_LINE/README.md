# 7_containment_LINE — are the EDTA/RM2 LINEs contained within HiTE's?

**What was done**: use 80-80-80 to decide directly whether each EDTA/RM2 LINE is contained within a
**single** HiTE LINE. Up to this point every containment rate had been **proxy evidence** obtained by
projecting through gold-standard coordinates; this directory provides **direct evidence**.

**Date**: 2026-08-16 **Input**: read-only, RLB step1's `03.merge_db/step1_combined_raw.fa` (before redundancy removal)

## Criterion

Wicker et al. 2007, with coverage computed on the **shorter sequence, i.e. the query side** (the opposite of
cd-hit's `-aL`): HSP identity >= 80% and alignment length >= 80 bp, and the qualifying HSPs of a given
(query, subject) pair, once merged in query coordinates, must cover >= 80% of the query length. The query is
called contained as soon as any one HiTE sequence satisfies this.

The blastn parameters are word for word those of `5_check_LINE/0_bin/run_blastn.sh`
(`-task blastn -evalue 1e-5 -word_size 11`), which keeps this comparable with the convention of the existing analyses.

## Results (`6_summary/containment_by_species.tsv`)

| Species | n | No hit | 0<cov<0.8 | **Contained** | Containment rate |
|---|---|---|---|---|---|
| A. thaliana | 45 | 34 | 3 | 8 | 17.8% |
| O. sativa | 115 | 79 | 4 | 32 | 27.8% |
| D. rerio | 536 | 172 | 59 | 305 | 56.9% |
| Z. mays | 48 | 18 | 5 | 25 | 52.1% |
| D. melanogaster | 109 | 9 | 28 | 72 | 66.1% |

**Conclusion: it does not hold that they are always contained within HiTE**; the containment rate runs from
17.8% to 66.1%, an extremely steep gradient across the five species.

## Three points that must be read before interpreting

1. **The distribution is strongly bimodal**: either cov >= 0.8 or no hit at all; the intermediate state
   (0.5–0.8) amounts to just 33 entries across all five species.
2. **What gets contained is mostly the truncated version**: of the 305 contained zebrafish entries, 236 (77%)
   are classified E_truncated — confirming that what EDTA/RM2 contribute are truncated copies of the same families.
3. **No hit != a unique contribution**: most no-hit entries are truncated fragments or mislabelled entries.
   After cross-tabulating against the bucket_gold of `5_check_LINE`, the true LINEs that HiTE genuinely lacks
   altogether come to only 14 in Arabidopsis / 18 in rice / 12 in zebrafish / 1 in maize / 0 in fruit fly,
   45 in total.

## Reproduction

\`\`\`bash
bash 0_bin/run_all_containment.sh
\`\`\`

`0_bin/`: extract_line.py (extract the sequences) → run_blastn_containment.sh (build database + align) → containment.py (adjudicate).
The per-species outputs are in `<n>_<Species>/{0_extract,1_blastn,2_result}`.

## Pitfalls

1. Coverage is computed on the **query side**, which is what containment means, and is the opposite direction
   from RLB step2's `-aL 0.8` (the long-sequence side).
2. The Arabidopsis gold side was never usable in the first place (TAIR10 is a copy-level annotation), so its
   bucket cross-tabulation must be down-weighted when read.
3. The maize/fruit fly LINE gold standards hold only 32/44 entries (thin_gold), so the entry-level numbers are
   small and the percentages unstable.
