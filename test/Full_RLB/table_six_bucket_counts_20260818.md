# Table S_x Six-bucket triage counts for the entries of each source in the RLB library (SINE and LINE)

Generated 2026-08-18. Every number is computed on the fly by `_make_table_buckets6.py` from the output files
listed below; no alignment was rerun and no criterion recomputed.

**Data provenance**

| Content | File | Columns used |
|---|---|---|
| SINE six-bucket counts | `3_plot/0_data/p10_buckets6_sine.tsv` | `species` / `source` / `bucket` / `n` |
| LINE six-bucket counts | `6_plot_LINE/0_data/q7_buckets6.tsv` | `species` / `source` / `bucket` / `n` |
| Gold-standard entry counts and guard, SINE side | `4_SINE_multispecies/6_summary/summary_by_species.tsv` | `gold_sine_n` / `evaluable` / `n_sine_seqs` |
| Gold-standard entry counts and coverage-side availability, LINE side | `6_plot_LINE/0_data/q4_xspecies.tsv` | `gold_line_n` / `gold_line_med_len` / `thin_gold` / `gold_side_usable` / `n_line_seqs` |

**Bucket names and the English keys printed in the figures** (in the order the buckets appear in the figures;
main figure (E) and companion figure (B) use the same order)

| Bucket order | Bucket name | Machine key | SINE legend key | LINE legend key |
|---|---|---|---|---|
| 1 | complete | `A_true_SINE` / `A_true_LINE` | true SINE | full-length |
| 2 | truncated | `E_truncated` | truncated | truncated |
| 3 | fragment only | `B2_overextended` | fragment only | fragment only |
| 4 | fragment within another element | `B1_chimeric` | fragment in TE | fragment in TE |
| 5 | misclassified | `C_mislabeled` | no SINE | no LINE |
| 6 | unresolved | `D_unresolved` | no match | no match |

Each cell reads `count (percentage of that row's n)`; `n` = the number of entries that the source labels with
that class in that species = the sum of the six buckets.
Percentages are computed against that row's n and rounded to one decimal, so the six percentages in a row may
sum to 99.9% or 100.1%.
`-` means the cell has no data (for the reason, see the status column and the notes below the table).


## 1. SINE six-bucket counts (five species; maize and fruit fly aborted by the guard)

| Species | Source | n | complete<br>true SINE | truncated<br>truncated | fragment only<br>fragment only | fragment within another element<br>fragment in TE | misclassified<br>no SINE | unresolved<br>no match | Status / notes |
|---|---|---|---|---|---|---|---|---|---|
| *A. thaliana* | Repbase | 30 | 10 (33.3%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 17 (56.7%) | 3 (10.0%) | - |
| *A. thaliana* | Dfam | 6 | 4 (66.7%) | 0 (0.0%) | 0 (0.0%) | 1 (16.7%) | 1 (16.7%) | 0 (0.0%) | small sample n<20 |
| *A. thaliana* | HiTE | 7 | 6 (85.7%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 1 (14.3%) | small sample n<20 |
| *A. thaliana* | EDTA | 0 | - | - | - | - | - | - | no output |
| *A. thaliana* | RM2 | 0 | - | - | - | - | - | - | no output |
| *O. sativa* | Repbase | 23 | 18 (78.3%) | 0 (0.0%) | 1 (4.3%) | 0 (0.0%) | 0 (0.0%) | 4 (17.4%) | - |
| *O. sativa* | Dfam | 16 | 12 (75.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 4 (25.0%) | small sample n<20 |
| *O. sativa* | HiTE | 30 | 22 (73.3%) | 0 (0.0%) | 2 (6.7%) | 0 (0.0%) | 3 (10.0%) | 3 (10.0%) | - |
| *O. sativa* | EDTA | 0 | - | - | - | - | - | - | no output |
| *O. sativa* | RM2 | 0 | - | - | - | - | - | - | no output |
| *D. rerio* | Repbase | 18 | 18 (100.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | self-hit; small sample n<20 |
| *D. rerio* | Dfam | 15 | 13 (86.7%) | 1 (6.7%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 1 (6.7%) | self-hit; small sample n<20 |
| *D. rerio* | HiTE | 31 | 24 (77.4%) | 2 (6.5%) | 0 (0.0%) | 0 (0.0%) | 4 (12.9%) | 1 (3.2%) | - |
| *D. rerio* | EDTA | 40 | 4 (10.0%) | 0 (0.0%) | 2 (5.0%) | 21 (52.5%) | 11 (27.5%) | 2 (5.0%) | - |
| *D. rerio* | RM2 | 48 | 2 (4.2%) | 1 (2.1%) | 2 (4.2%) | 41 (85.4%) | 1 (2.1%) | 1 (2.1%) | - |
| *Z. mays* | Repbase | - | - | - | - | - | - | - | guard abort |
| *Z. mays* | Dfam | - | - | - | - | - | - | - | guard abort |
| *Z. mays* | HiTE | - | - | - | - | - | - | - | guard abort |
| *Z. mays* | EDTA | - | - | - | - | - | - | - | guard abort |
| *Z. mays* | RM2 | - | - | - | - | - | - | - | guard abort |
| *Drosophila melanogaster* | Repbase | - | - | - | - | - | - | - | guard abort |
| *Drosophila melanogaster* | Dfam | - | - | - | - | - | - | - | guard abort |
| *Drosophila melanogaster* | HiTE | - | - | - | - | - | - | - | guard abort |
| *Drosophila melanogaster* | EDTA | - | - | - | - | - | - | - | guard abort |
| *Drosophila melanogaster* | RM2 | - | - | - | - | - | - | - | guard abort |

Number of gold-standard entries whose class is SINE: *A. thaliana* 522; *O. sativa* 239; *D. rerio* 18; *Z. mays* 0; *Drosophila melanogaster* 0.

## 2. LINE six-bucket counts (five species)

| Species | Source | n | complete<br>full-length | truncated<br>truncated | fragment only<br>fragment only | fragment within another element<br>fragment in TE | misclassified<br>no LINE | unresolved<br>no match | Status / notes |
|---|---|---|---|---|---|---|---|---|---|
| *A. thaliana* | Repbase | 112 | 99 (88.4%) | 0 (0.0%) | 2 (1.8%) | 8 (7.1%) | 0 (0.0%) | 3 (2.7%) | coverage side unusable |
| *A. thaliana* | Dfam | 36 | 20 (55.6%) | 7 (19.4%) | 1 (2.8%) | 1 (2.8%) | 1 (2.8%) | 6 (16.7%) | coverage side unusable |
| *A. thaliana* | HiTE | 20 | 19 (95.0%) | 0 (0.0%) | 0 (0.0%) | 1 (5.0%) | 0 (0.0%) | 0 (0.0%) | coverage side unusable |
| *A. thaliana* | EDTA | 19 | 10 (52.6%) | 0 (0.0%) | 2 (10.5%) | 2 (10.5%) | 1 (5.3%) | 4 (21.1%) | coverage side unusable; small sample n<20 |
| *A. thaliana* | RM2 | 26 | 15 (57.7%) | 1 (3.8%) | 2 (7.7%) | 1 (3.8%) | 0 (0.0%) | 7 (26.9%) | coverage side unusable |
| *O. sativa* | Repbase | 161 | 95 (59.0%) | 15 (9.3%) | 39 (24.2%) | 0 (0.0%) | 0 (0.0%) | 12 (7.5%) | - |
| *O. sativa* | Dfam | 101 | 20 (19.8%) | 29 (28.7%) | 10 (9.9%) | 0 (0.0%) | 4 (4.0%) | 38 (37.6%) | - |
| *O. sativa* | HiTE | 109 | 71 (65.1%) | 15 (13.8%) | 14 (12.8%) | 0 (0.0%) | 4 (3.7%) | 5 (4.6%) | - |
| *O. sativa* | EDTA | 58 | 17 (29.3%) | 15 (25.9%) | 4 (6.9%) | 1 (1.7%) | 1 (1.7%) | 20 (34.5%) | - |
| *O. sativa* | RM2 | 57 | 17 (29.8%) | 17 (29.8%) | 2 (3.5%) | 0 (0.0%) | 1 (1.8%) | 20 (35.1%) | - |
| *D. rerio* | Repbase | 393 | 393 (100.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | self-hit |
| *D. rerio* | Dfam | 282 | 278 (98.6%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 3 (1.1%) | 1 (0.4%) | self-hit |
| *D. rerio* | HiTE | 332 | 274 (82.5%) | 23 (6.9%) | 1 (0.3%) | 2 (0.6%) | 32 (9.6%) | 0 (0.0%) | - |
| *D. rerio* | EDTA | 265 | 46 (17.4%) | 181 (68.3%) | 7 (2.6%) | 14 (5.3%) | 9 (3.4%) | 8 (3.0%) | - |
| *D. rerio* | RM2 | 271 | 45 (16.6%) | 200 (73.8%) | 1 (0.4%) | 16 (5.9%) | 1 (0.4%) | 8 (3.0%) | - |
| *Z. mays* | Repbase | 659 | 57 (8.6%) | 26 (3.9%) | 391 (59.3%) | 0 (0.0%) | 0 (0.0%) | 185 (28.1%) | thin reference set |
| *Z. mays* | Dfam | 36 | 10 (27.8%) | 11 (30.6%) | 3 (8.3%) | 0 (0.0%) | 7 (19.4%) | 5 (13.9%) | thin reference set |
| *Z. mays* | HiTE | 91 | 46 (50.5%) | 14 (15.4%) | 26 (28.6%) | 0 (0.0%) | 4 (4.4%) | 1 (1.1%) | thin reference set |
| *Z. mays* | EDTA | 23 | 7 (30.4%) | 5 (21.7%) | 4 (17.4%) | 0 (0.0%) | 0 (0.0%) | 7 (30.4%) | thin reference set |
| *Z. mays* | RM2 | 25 | 6 (24.0%) | 10 (40.0%) | 2 (8.0%) | 0 (0.0%) | 1 (4.0%) | 6 (24.0%) | thin reference set |
| *Drosophila melanogaster* | Repbase | 57 | 53 (93.0%) | 1 (1.8%) | 1 (1.8%) | 0 (0.0%) | 1 (1.8%) | 1 (1.8%) | thin reference set |
| *Drosophila melanogaster* | Dfam | 181 | 125 (69.1%) | 44 (24.3%) | 12 (6.6%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | thin reference set |
| *Drosophila melanogaster* | HiTE | 83 | 78 (94.0%) | 4 (4.8%) | 0 (0.0%) | 0 (0.0%) | 1 (1.2%) | 0 (0.0%) | thin reference set |
| *Drosophila melanogaster* | EDTA | 45 | 19 (42.2%) | 25 (55.6%) | 1 (2.2%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | thin reference set |
| *Drosophila melanogaster* | RM2 | 64 | 32 (50.0%) | 18 (28.1%) | 12 (18.8%) | 0 (0.0%) | 1 (1.6%) | 1 (1.6%) | thin reference set |

Number of gold-standard entries whose class is LINE (median length): *A. thaliana* 1447 entries (302.0 bp); *O. sativa* 90 entries (1991.0 bp); *D. rerio* 393 entries (4196.0 bp); *Z. mays* 32 entries (6587.5 bp); *Drosophila melanogaster* 44 entries (4662.0 bp).

## 3. The part that can be checked directly against the figures

Main figure (E) and companion figure (B) plot only the three de novo sources for zebrafish; the six-bucket
counts for each row of the two panels are as follows
(★ as of 2026-08-18 the figures print only those numbers that fit inside their bucket, and the full string is
no longer printed at the right of each row):

- Main figure (E) HiTE `24·2·0·0·4·1` (n = 31)
- Main figure (E) EDTA `4·0·2·21·11·2` (n = 40)
- Main figure (E) RM2 `2·1·2·41·1·1` (n = 48)
- Companion figure (B) HiTE `274·23·1·2·32·0` (n = 332)
- Companion figure (B) EDTA `46·181·7·14·9·8` (n = 265)
- Companion figure (B) RM2 `45·200·1·16·1·8` (n = 271)

## 4. How to read this table

1. **This table is the only carrier for the numbers the figures cannot print.** On 2026-08-18 the per-bucket
   count strings at the right of each row were deleted from both panels, so counts that do not fit inside
   their own bucket now have no carrier in the figure at all and can only be read here.
   In companion figure (B) four buckets are under 0.4 mm wide at a 170 mm text block width and invisible to
   the eye (measured: "fragment only" 0.18 mm and "fragment within another element" 0.37 mm for *D. rerio*
   HiTE; "fragment only" 0.22 mm and "misclassified" 0.22 mm for RM2); the narrowest bucket in main figure
   (E) is 1.22 mm.
   (These are the values measured after the data area reclaimed its margins; the old values of
   0.14/0.28/0.17/0.17 mm and 0.93 mm date from the period when the data area was narrower and are void.)
2. **The zebrafish gold standard is the library's Repbase source itself**, so this species' Repbase row is a
   self-hit identity and its Dfam row is highly homologous with it; neither is treated as an object of
   evaluation in the figures (main figure (E) and companion figure (B) plot only the three de novo sources).
   They are reproduced here for checking.
3. **The Arabidopsis LINE six-bucket classification depends on the coverage-side criterion, and the coverage
   side is unusable for this species** (the gold standard is a copy-level annotation rather than a consensus
   library, and the gold-standard LINE median is only 302 bp). This species' whole set of numbers is archival
   only and is not interpreted; companion figure (D) is therefore left entirely blank.
4. **The SINE side has no data for maize or fruit fly because the guard aborted**: both gold-standard
   libraries contain 0 entries whose class is SINE, the triage criterion therefore does not hold, and the
   pipeline aborts of its own accord without producing results. This is a result, not missing data.
   Both species do in fact have entries on the query side (*Z. mays* 81 in total (Repbase 67 / Dfam 7 / HiTE 7); *Drosophila melanogaster* 1 in total (Dfam 1)); there is simply no way to adjudicate them.
5. **Outside zebrafish, EDTA and RM2 produce no SINE entries at all** (n = 0). This is a genuine zero output,
   not zero accuracy, and not absence either — both took part in the merged library.
6. **The maize and fruit fly LINE gold standards hold only 32 and 44 entries**, which counts as a thin
   reference set; their percentages should be down-weighted when read.
7. Rows whose n is below 20 are flagged as small samples, and their percentages are indicative only.
