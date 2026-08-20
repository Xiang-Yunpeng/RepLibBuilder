# 2_check_SINE — Gold-standard comparison of the zebrafish SINE labels

**What this does**: takes every sequence whose normalized class is SINE in the zebrafish five-source
merged library (152 entries) and runs bidirectional blastn against the gold-standard zebrafish
Repbase library (2,641 entries), to work out what those unusually long "SINEs" from EDTA/RM2 really are.

**Date**: 2026-08-18 (**triage expanded from five buckets to six**: the gold-side frame of reference
and the new `E_truncated` bucket were added on 2026-08-17, see §8; a column-indexing bug in the
verification script was fixed on 2026-08-18, see §9. The earlier 2026-08-14 revision log is in §7)
  **Environment**: BLAST+ 2.12.0+ (`/usr/bin`, same version as `2_eval/3_evalC`) + conda base python 3.12.2

---

## 1. How to reproduce (four steps, in directory-number order)

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base

B=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/2_check_SINE
M=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/Zebrafish/1_RLB/step1/step1_result/03.merge_db/step1_combined_raw.fa
G=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Model_Organism/Danio_rerio/TE_lib/Public/Repbase_zebra_fixed.normalized.fa

python3 $B/0_extract/extract_sine.py $M $B/0_extract/SINE_query.fa $B/0_extract/SINE_query.tsv
bash    $B/1_blastn/run_blastn.sh
python3 $B/2_classify/classify_sine.py $B/1_blastn/SINE_vs_gold.m6 $B/0_extract/SINE_query.tsv $G $B/2_classify
python3 $B/3_verify/verify_sine.py $B $M $G          # independent verification, currently 11 checks
```

When the criteria are changed there is a separate regression script that **checks specifically that
"not one character of the strict set has changed"** (three layers: byte-wise comparison of the first
28 columns of `coverage.tsv` / the new column `bucket_strict` equal to the old column `bucket`
everywhere / per-bucket counts):

```bash
python3 $B/2_classify/check_strict_regression.py <2_classify directory before the change> <output directory after the change>
```

The third argument to `classify_sine.py` is the gold-standard library itself, used only to count how
many of its entries have class SINE: **if that count is 0 the script aborts with an error**
(exit code 1, no output produced). Maize `Corn_TE02052020.normalized.fa` (1,477 entries) and fruit fly
`MCTE_renamed.normalized.fa` (165 entries) both measure 0 SINE entries; running them anyway would
classify every query sequence as `C_mislabeled`, and that is a false conclusion — the real reason is
simply that the gold standard has no SINE category at all.

Input file md5s: merged library `c54b8223d9b842ac3935d06dd0200cc0`, gold standard
`173d0f50849a10baee95f3a729be7e77`, `SINE_vs_gold.m6` `59e5b604d39b0d51bb11ba401e22fe94`.

## 2. Criteria

**The blastn parameters are taken verbatim from `2_eval/3_evalC` (BM_RLB)**:
`-task blastn -evalue 1e-5 -word_size 11`, with `makeblastdb` run without `-parse_seqids`
(headers contain `#` and `/`, which that flag would break the IDs on).

Two readings are produced:

| Convention | Criterion | Purpose |
|---|---|---|
| `bm_rlb_tier80.tsv` | Following evalC: HSPs merged per (query, subject); ident ≥80%, coverage ≥0.80 on both sides, alignment length ≥80 bp | Same convention as the existing benchmark in the manuscript |
| `coverage.tsv` / `buckets.tsv` | Query-side intervals merged within each gold-class group, giving `sine_frac` (the fraction of query bases covered by gold-standard SINEs); since 2026-08-17 the gold-side coverage `max_gold_cov` is reported as well | Triage |

### 2.1 Two frames of reference, two sets of buckets (since 2026-08-17)

The original version had only the **query-side frame of reference**: every ratio has `qlen` (the
query's own length) as its denominator, and the question asked is "how many of this query's bases are
genuine SINE?". That is sensitive to **over-extension** (`B1_chimeric` / `B2_overextended` both
describe the extra stretch), but **structurally blind to truncation** — a fragment covering only a
third of a gold-standard SINE still has a `sine_frac` close to 1.0 and is taken by the first branch
as `A_true_SINE`.

The gold-side raw material had in fact been there all along (`load()` stores the subject-side
intervals and the full length of each gold-standard entry); it was just that only `bm_rlb_tier80()`
ever used it, and there it was pinned behind the 0.80 bidirectional coverage threshold with its range
clamped to [0.80, 1.00] — **the truncated sequences are precisely the ones that threshold discards and
writes out as `has_partner=NO`**. It is now emitted as-is with no threshold, so the same data yields
two parallel sets of buckets, both written into `coverage.tsv`:

| Column | Buckets | Criterion | Role |
|---|---|---|---|
| `bucket_strict` | 5 | character-for-character identical to before the change (the `bucket` column is kept and always equals it) | baseline / control |
| `bucket_gold` | 6 | inserts an `E_truncated` **before** A | ★ the current primary convention; used by both the figures and the summary tables |

### 2.2 The six buckets (`bucket_gold`)

**The table below is ordered by decision order** (top to bottom inside `assign_gold()`; the first
match returns). "Contains a SINE component" = `sine_bp ≥ 80` **or** `sine_frac ≥ 0.50` (two
independent thresholds, see the end of this section).

| Decision order | Panel order in figure | Key | Criterion | Gloss |
|---|---|---|---|---|
| 1 | 1 | `A_true_SINE` | contains a SINE component, `sine_frac ≥ 0.50` and `max_gold_cov ≥ 0.50` | complete |
| 2 | 2 | `E_truncated` | contains a SINE component, `sine_frac ≥ 0.50`, but **`max_gold_cov < 0.50`** | truncated |
| 3 | **4** | `B1_chimeric` | contains a SINE component (but `sine_frac < 0.50`), and `other_frac ≥ 0.50` | fragment within another element |
| 4 | **3** | `B2_overextended` | contains a SINE component (but `sine_frac < 0.50`), flanks unassigned | fragment only |
| 5 | 5 | `C_mislabeled` | no SINE component, `any_frac ≥ 0.50` | misclassified |
| 6 | 6 | `D_unresolved` | nothing of the kind found in the gold standard | unresolved |

★ `E_truncated` **must be inserted before A**, otherwise a truncated fragment — whose `sine_frac` is
close to 1.0 — is taken by A in the first branch and this branch can never be reached.
★ **The panel order in the figure differs from the decision order**: the figure runs
A → E → **B2 → B1** → C → D ("fragment only" comes before "fragment within another element").
The column order of `buckets.tsv` and the row order of `p10` / `q7` follow the **decision order**;
plotting and verification always take their values from `BUCKET_ORDER` in `plot_style.py`.
See `3_plot/README.md` §4.1 and its pitfall 15.

"Contains a genuine SINE fragment" uses two **independent** thresholds: `sine_bp ≥ 80` **or**
`sine_frac ≥ cutoff`. The old formulation `floor = min(80, 0.5×qlen)` degenerates, when `qlen < 160`,
into `sine_bp ≥ 0.5×qlen`, i.e. `sine_frac ≥ 0.50`, which is identical to the criterion for bucket A
(cutoff 0.50) — making buckets B1/B2 **unreachable for short sequences** (dead branches).
At the primary cutoff of 0.50 the two formulations are mathematically equivalent (verified entry by
entry on all 152 sequences); they differ only at the 0.70 level of the sensitivity table
(one 121 bp Dfam sequence with `sine_bp` 63 moves from `B1` to `C`).

### 2.3 The two cutoffs

- `SINE_FRAC_CUT = 0.50` (query side): taken from an observed gap — the control group
  (Repbase/Dfam/HiTE) has Q25 = 0.836 and EDTA/RM2 has Q75 = 0.210, with no samples in between.
- `GOLD_COV_CUT = 0.50` (gold side, new): set to the same value as in
  `5_check_LINE/0_bin/classify_line.py`, and also to the same value as the one above, so that the
  tables from the two pipelines can be read side by side. ★ **Deliberately not 0.80** — that would
  coincide with `MIN_COV` in `bm_rlb_tier80`, which would merge two distinct questions ("is there a
  corresponding family at all?" and "how much of it is covered?") into one.

`threshold_sensitivity.tsv` now has **`judgement` as its first column** (two blocks,
`strict_sine_frac` and `gold_cov`), each at 0.30/0.50/0.70. The conclusion does not depend on the
cutoff: moving the gold side from 0.30 to 0.70 takes zebrafish `E_truncated` from 2 entries to 10,
while the B1 dominance of EDTA/RM2 (21/40, 41/48) does not budge by a single cell.
There is also `gold_cov_dist.tsv`, which records the five-number summary of `max_gold_cov` and the
median length ratio for each source (measured here: the median `max_gold_cov` is 1.000 for
Repbase/Dfam/HiTE, 0.781 for EDTA and 0.970 for RM2, and yet the **median length ratio of the latter
two is 9.876 / 8.781** — over-extended, not truncated).

## 3. Results

### 3.1 Where the bases go (the single most compelling table)

| Source | n | Total bp | Covered by gold-standard SINE | Covered by gold-standard non-SINE | Entirely unassigned |
|---|---|---|---|---|---|
| Repbase | 18 | 6,306 | 100.0% | 0.0% | 0.0% |
| Dfam | 15 | 4,917 | 91.4% | 1.0% | 7.6% |
| HiTE | 31 | 9,724 | 76.7% | 17.0% | 6.3% |
| **EDTA** | 40 | 126,254 | **7.3%** | **79.2%** | 13.5% |
| **RM2** | 48 | 184,526 | **8.9%** | **79.6%** | 11.6% |

The bases in those EDTA/RM2 "SINEs" are **not "missing from the gold standard"; they are "filed under
a different class"**. Incompleteness of the gold standard can at most account for EDTA's 13.5% and
RM2's 11.6%; it cannot account for that 79% block.

### 3.2 Triage (both conventions side by side; figures taken from `2_classify/buckets.tsv`)

**gold convention (current primary convention, six buckets)**:

| Source | n | A_true_SINE | E_truncated | B1_chimeric | B2_overextended | C_mislabeled | D_unresolved |
|---|---|---|---|---|---|---|---|
| Repbase | 18 | 18 | 0 | 0 | 0 | 0 | 0 |
| Dfam | 15 | **13** | **1** | 0 | 0 | 0 | 1 |
| HiTE | 31 | **24** | **2** | 0 | 0 | 4 | 1 |
| **EDTA** | 40 | **4** | 0 | 21 | 2 | 11 | 2 |
| **RM2** | 48 | **2** | **1** | 41 | 2 | 1 | 1 |

**strict convention (the old five buckets, kept as baseline/control; `E_truncated` is always 0)**:

| Source | n | A_true_SINE | B1_chimeric | B2_overextended | C_mislabeled | D_unresolved |
|---|---|---|---|---|---|---|
| Repbase | 18 | 18 | 0 | 0 | 0 | 0 |
| Dfam | 15 | 14 | 0 | 0 | 0 | 1 |
| HiTE | 31 | 26 | 0 | 0 | 4 | 1 |
| **EDTA** | 40 | **4** | 21 | 2 | 11 | 2 |
| **RM2** | 48 | **3** | 41 | 2 | 1 | 1 |

**The difference between the two sets is exactly those few entries judged truncated**
(strict's A = gold's A + E): Dfam 14 = 13+1, HiTE 26 = 24+2, RM2 3 = 2+1; EDTA has not a single one
(its defect is over-extension, not truncation).
★ For zebrafish the direction of the conclusion is **entirely unchanged**: the "SINEs" of EDTA 34/40
and RM2 44/48 are still not genuine SINEs; the six-bucket scheme merely pulls out of A those few
control-group entries that "are SINEs but were built too short".

★ When citing, always **qualify by judgement**: `buckets.tsv` has both a strict row and a gold row for
the same source, so a bare `grep HiTE` picks up 26 and 24 at once (see pitfall 13).

### 3.3 Where the bulk actually belongs: DNA transposons

`dom_class` (the gold-standard class covering the most query bases; **ties are explicitly resolved to
non-SINE**, see §4 item 12):

| Source | n | DNA | SINE | LTR | LINE | Satellite | Other | No hit |
|---|---|---|---|---|---|---|---|---|
| Repbase | 18 | 5 | 13 | 0 | 0 | 0 | 0 | 0 |
| Dfam | 15 | 7 | 7 | 0 | 0 | 0 | 0 | 1 |
| HiTE | 31 | 10 | 17 | 1 | 0 | 0 | RC 1 / Unknown 1 | 1 |
| **EDTA** | 40 | **29** | **3** | 4 | 1 | 2 | 0 | 1 |
| **RM2** | 48 | **41** | **1** | 3 | 1 | 1 | 0 | 1 |

The control group's SINE counts are lower than they would be if ties were resolved to SINE
(Repbase 18→13, Dfam 11→7, HiTE 20→17, RM2 2→1), because inside the gold standard SINE and DNA share
cross-class homology (§4.5): these sequences are **covered over their full length equally** by
gold-standard entries of both classes, so their `dom_bp` values tie exactly. The DNA dominance of
EDTA/RM2 (29/40, 41/48) is unaffected by the tie rule.

### 3.4 BM_RLB tier-80, same convention

| Source | Has a corresponding family | gold class of the match |
|---|---|---|
| Repbase | 18/18 | SINE 18 |
| Dfam | 11/15 | SINE 11 |
| HiTE | 22/31 | SINE 19 / DNA 2 / Unknown 1 |
| EDTA | 14/40 | DNA 9 / SINE 3 / LTR 1 / Satellite 1 |
| **RM2** | 18/48 | DNA 13 / LTR 4 / Satellite 1, **0 SINE entries** |

### 3.5 Why RLB's diagnosis did not catch this

★ **First, a selection bias to be clear about (corrected 2026-08-14)**: the extraction criterion of
this pipeline is "**currently classed as SINE** in the merged library", so any entry whose class RLB
changed is by construction never pulled in. "Corrected = 0 among these 119 entries" is therefore an
artefact of the criterion, and must not be read as "RLB corrected nothing". Measured: the three
de novo source libraries label a total of **123 entries** as SINE
(HiTE 34 + EDTA 40 + RM2 49, counted from each source's `02.denovo_db/*/\*_clean.fa`), of which
**RLB corrected 4** (all flagged `Corrected` with their class changed, and hence excluded here):

| Merged-library entry | Source class | Length |
|---|---|---|
| `HiTE_Corrected_Denovo_Non_LTR_5#LINE/Unknown` | SINE/tRNA | 373 bp |
| `HiTE_Corrected_Denovo_Non_LTR_6#LINE/Unknown` | SINE/tRNA | 397 bp |
| `HiTE_Corrected_TIR_141#LTR/DIRS` | SINE/tRNA | 615 bp |
| `RM2_Corrected_ltr-1_family-637#PLE/Unknown` | SINE/5S-Deu-L2 | **13,105 bp** |

The correct statement is: **RLB corrected 4 of 123, and the remaining 119 fall into a blind spot of
the rules** (the only diagnostic labels among those 119 are `Exempted` 58 + `Unverified` 61 — indeed
no Confirmed/Corrected/Recovered). In the source, `tesorter_scorer.py:389` defines `Exempted` as
"a SINE/MITE under 1000 bp, no domain but structurally legitimate", so the short ones are actively
exempted, while the long ones fall to Unverified because SINEs have no coding domain and are not in
`_DOMAIN_BEARING_CLASSES`. **This is a blind spot of the rules, not a diagnostic failure** — and it is
exactly why external evidence (TEsorter) and structural priors (length / source × class filtering)
have to coexist as two separate mechanisms; it also shows that when the external evidence is strong
enough (as with that 13 kb "SINE") the diagnosis can indeed correct it.

★ Incidental finding: the exemption rule not only misses the long ones, it **actively waves through
short false SINEs** — the EDTA `Exempted` sequences of 94/101/114/115/127 bp all have `sine_frac`
0.000.

---

## 4. Pitfalls and limitations that must be stated

1. **★ `top_hit()` used to have a bug (fixed 2026-08-14)**: the original implementation **summed** the
   bitscores of all HSPs for a given (query, subject) pair, which systematically favoured subjects
   that are "long and contain multiple internal copies" (one stretch of query hitting two copies
   inside the subject is scored twice, producing `best_aln > qlen`). Under that convention 8 of the
   18 gold-standard SINEs failed to recognize themselves. It now takes the **highest bitscore of any
   single HSP**, and `dom_class` (by covered bases) was added as a robust indicator that does not
   depend on the bitscore convention. After the fix Repbase recognizes itself 18/18.
   **A second fix the same evening**: although the winner was by then chosen per single HSP, the
   reported `best_aln`/`best_ident` were still sums over all HSPs of the (q,s) pair (65 of the 148
   rows with hits had `best_aln > qlen`, maximum ratio 5.79); they now record the `length` and
   `pident` **of the winning HSP itself**. The columns `best_gold`/`best_class` changed in 0 rows,
   `best_aln` in 59 and `best_ident` in 57. After the fix 36 rows still have `best_aln > qlen`
   (maximum ratio 1.129) — that is because the alignment column count includes gap columns on the
   query side, which is normal; `3_verify` guards it with the hard invariant "the query span of that
   HSP ≤ qlen".
   ★ Note that `2_eval/3_evalC/evalC_classify.py` also uses the summing convention;
   `bm_rlb_tier80.tsv` **keeps** the sum for comparability with the benchmark (there the bidirectional
   80% coverage filter is applied first, so the impact is limited), but **the triage results always
   use the corrected convention**.

2. **★ The 18 Repbase entries are not an independent control**: they are the very 18 SINEs of the
   gold-standard library, with character-identical IDs — 100% a self-hit identity. In the text they
   can serve only as a **scale marker**, never as "validation of the method".

3. **★ Dfam does not count as an independent control either**: 10 of its 15 entries have a
   near-identical counterpart in Repbase (ident ≥95%, coverage ≥0.90 on both sides); the curated
   zebrafish entries of Dfam come from the same set of families as Repbase.
   **The only genuinely independent positive control is HiTE** (only 5/31 = 16.1% have a
   near-identical counterpart), of which 26/31 are judged A; its own 4 `C_mislabeled` entries (12.9%)
   set the error-rate baseline under the same criteria, against which EDTA's 34/40 = 85% stands out.

4. **"No corresponding family" ≠ "no homology"**: the low hit rate under tier-80 is mainly an effect
   of the hard **≥0.80 bidirectional coverage** threshold. The fraction of EDTA/RM2 bases covered by
   gold-standard entries of any class is in fact as high as 86.5% / 88.4%. Word the manuscript
   accordingly.

5. **Cross-class SINE↔DNA homology exists inside the gold standard**: of the 170 gold-standard entries
   hit by the genuine-SINE control group, 100 have class DNA. This has to be acknowledged in the
   discussion.

6. **The objection "there is no tRNA-V in the gold standard" does not hold**: the subtypes of the 18
   gold-standard entries are tRNA 12 / 5S 3 / Unknown 3, so nothing is literally called tRNA-V —
   but **the families are there**: the 6 `tRNA-V-RTE` entries of Dfam all have `sine_frac` 0.95–1.00
   and correspond respectively to Repbase's SINE2-5_DR / HE1_DR1 / DANA / SINE2-3_DR
   (ident 95.4–98.9, mutual full-length coverage). For the same `SINE/tRNA-V` label: HiTE's 2 entries
   have a median `sine_frac` of 1.000, EDTA's 33 entries a median of 0.067, RM2's 44 entries a median
   of 0.107.

7. **A length effect has been ruled out**: within the `qlen < 800` subset, HiTE (n=31) has a median
   `sine_frac` of 0.947 vs 0.290 for EDTA+RM2 (n=22), Mann-Whitney p = 6.7e-4. The 94–127 bp short
   sequences from EDTA likewise have `sine_frac` 0.000.

8. **Label provenance: the corrected statement (2026-08-14)**. The original text said
   "`mapping_report.tsv` shows `changed=NO` throughout"; two things about that were untrue:
   (a) there is **no** `mapping_report.tsv` at all under `Full_RLB/` — the only one is at
   `Model_Organism/Danio_rerio/TE_lib/mapping_report.tsv`, timestamped 2026-05-27 23:24, i.e.
   **earlier than** the merged library used here (2026-08-13 22:31), and produced by a different
   normalization run;
   (b) the SINE-related rows in that file are not all `NO` — `EDTA SINE? -> SINE/Unknown changed=YES`
   (1 row), `HiTE SINE -> SINE/Unknown changed=YES` (1 row), `HiTE SINE? -> SINE/Unknown changed=YES`
   (1 row).
   **What still holds**: every one of those `YES` rows is a subfamily-level completion or removal of a
   question mark, with the class remaining SINE throughout; nowhere in the table is a non-SINE class
   changed into SINE. Moreover the SINE counts in that table match the source libraries used here one
   for one (EDTA 1+33+4+2 = 40, HiTE 34, RM2 49), showing that the normalization rules are
   deterministic and consistent across the two runs.
   The conclusion stands: **the SINE labels do come from EDTA/RM2 themselves** — but when citing this,
   state the source file and its timestamp, and do not cite it as a file under `Full_RLB/`.

9. **3 of the 4 zero-hit entries are `SINE/Alu`** (one each from Dfam / HiTE / RM2). Alu is
   primate-specific and has no business being in zebrafish — the label itself is wrong, which can
   serve as additional corroboration.

10. The gold-standard library contains 376 non-IUPAC nucleotide characters (all X, spread over 5
    sequences: `Zisupton-N1_DR` 364, `TDR19` 9, and 1 each in 3 others), i.e. 0.005% of 7.5 Mb.
    The original text saying "blastn treats them as N" was wrong: **blastn deletes them outright** —
    of those 5 sequences, the 4 that appear in the m6 have `slen` exactly equal to the fasta length
    minus the number of X (1535→1534, 1535→1534, 1629→1628, 392→383). Consequence: the coordinate
    system of those 4 subjects shifts left as a whole, but the coverage statistics of this pipeline
    work on **query-side** intervals, and `slen` only enters the `gold_cov` denominator of
    `bm_rlb_tier80` (a discrepancy of ≤2.3%, and none of those 4 is a SINE), so it is negligible.

11. **`bm_rlb_tier80` differs from evalC in one convention (added 2026-08-14)**: evalC's
    `WHITELIST = {DNA, LINE, LTR, SINE, PLE, RC, Retroposon, Unknown}` **does not include Satellite**,
    so it discards outright any pair whose gold class is Satellite; this pipeline does not.
    For zebrafish this affects **2 entries**, both hitting the same gold-standard entry
    `Repbase_SAT-26_DR#Satellite/Unknown`:
    `EDTA_Unverified_TE_00007505#SINE/tRNA-V` (5,588 bp, ident 96.9) and
    `RM2_Unverified_rnd-1_family-196#SINE/tRNA-V` (4,970 bp, ident 98.9).
    That is: under the evalC convention these 2 would count as "no corresponding family", making EDTA
    13/40 and RM2 17/48. Keeping them is deliberate (they are themselves instances of "labelled SINE
    but actually a satellite repeat"), but it must be stated whenever the numbers are cited side by
    side in the text.

12. **The tie rule for `dom_class` (made explicit 2026-08-14)**: the original implementation broke ties
    by dictionary insertion order (= whichever class appeared first in the m6), which made the result
    depend on the line order of the file. It now **always resolves ties to non-SINE** (taking the
    alphabetically first among the tied non-SINE classes) and adds a `dom_tie` column to
    `coverage.tsv`. For zebrafish, **16 of the 152 entries tie** (Repbase 5 / Dfam 4 / HiTE 4 / RM2 3),
    15 of which change verdict as a result (14 `SINE→DNA`, 1 `LTR→DNA`). All of these ties come from
    the SINE↔DNA cross-class homology of §4.5: the same query is **covered over its full length
    equally** by gold-standard entries of both classes. The new rule is conservative (it works against
    calling a sequence a SINE), so **what it weakens is the control group; it does not affect the DNA
    dominance of EDTA/RM2**.

13. **★ Since 2026-08-17 the first column of `buckets.tsv` and `threshold_sensitivity.tsv` is
    `judgement`** (the `strict` and `gold` blocks coexist, doubling the number of rows), and the bucket
    columns went from 5 groups to 6. Two consequences:
    - **Anything downstream that reads by column position will silently read the wrong field.**
      `3_verify/verify_sine.py` fell into exactly this: it used to do `src = f[0]`, so once the new
      first column was added it was reading `strict`/`gold` instead of the source name
      (fixed 2026-08-18, see §9). Always **read these two tables by header**.
    - **Numbers must be cited with a `judgement` qualifier.** Each source has two rows, so a bare
      `grep` picks up strict's 26 and gold's 24 at once. The single-value convention is carried by
      `4_SINE_multispecies/6_summary/summary_by_species.tsv` (there `n_A_true_SINE` is unique and
      equals gold's 24, while the old five-bucket value is kept separately as `n_A_strict`).
14. **★ The gold-side frame of reference has a precondition: the gold standard must be a "consensus
    library".** If the gold standard is a **copy-level annotation** (its entries are themselves
    fragments), `max_gold_cov` will be close to 1.0 across the board and the `E_truncated` bucket will
    be nearly empty — **that does not mean "there is no truncation problem", it means this frame of
    reference cannot measure anything in that species**. Before interpreting the five-species table,
    check the length distribution of that species' gold-standard SINEs (Arabidopsis TAIR10 is the
    textbook case of a copy-level annotation). This is one and the same issue as "the whole
    Arabidopsis row is `gold side N/A`" over in `6_plot_LINE`.
15. **★ The decision order of the six buckets is not the panel order in the figure**: the decision
    order is A → E → B1 → B2 → C → D (`E_truncated` must be inserted before A, or it can never be
    reached), and the column and row orders of the tables follow it; the figure, however, draws
    A → E → **B2 → B1** → C → D. See §2.2 and `3_plot/README.md` §4.1.
16. **★ "Fixed upstream, not rerun downstream" leaves a wrong value hanging around indefinitely.**
    Case in point: the `dom_class` column of `3_plot/0_data/p5_sine_lengths.tsv` came from the
    **08-14 22:31** version of this directory's `coverage.tsv`, whereas the tie rule (§4 item 12) had
    already been fixed earlier that evening — the multi-species line already had the new values by
    08-14 23:41, while this directory's `coverage.tsv` was not rerun until 08-17 23:49. As a result
    p5's `dom_class` carried the old rule's values from 08-14 onwards, and only the 08-18 rerun of
    `make_data.py` produced correct values for the first time (15 of the 153 rows changed in that
    column alone, all of them ties resolved to `DNA`; corroboration: `n_dom_SINE`, counted from the
    same column, did not change by a single cell in the multi-species summary table).
    ★ If you change the criteria in this directory, **three downstream places have to be rerun with
    it**; the checklist is in pitfall 17.
17. **★ Checklist of what to rerun after changing the criteria** (skip one and you get
    self-contradictions of the "two different accuracies in the same figure" kind):
    1. `2_check_SINE/2_classify/classify_sine.py` → regenerate `coverage.tsv` / `buckets.tsv`
       / `threshold_sensitivity.tsv` / `gold_cov_dist.tsv`;
    2. `2_check_SINE/3_verify/verify_sine.py` (the multi-species version
       `4_SINE_multispecies/0_bin/verify_sine.py` is a **symlink** to it and follows automatically)
       → rerun once for each of the three species;
    3. `4_SINE_multispecies/0_bin/summarize.py` → regenerate `summary_by_species.tsv` /
       `buckets_by_species.tsv` / `hite_by_module.tsv`;
    4. `3_plot/0_data/make_data.py` **and** `make_scatter2d_sine.py` → p1–p8 and p9/p10 are the two
       halves of two different conventions and must be run together;
    5. Plotting: `3_plot/1_figure/plot_figures.py`, `6_plot_LINE/1_figure/plot_figure.py`.
    ★ One place known to be **out of date**: `4_SINE_multispecies/2_figure/` (`d3_frac_A.tsv` and
    `FigS_SINE_across_species.*` are still at 08-14/15, where zebrafish HiTE is still 26 / 0.839).
    That directory is outside the scope of this round — **rerun it before citing anything from it**.

---

## 5. To do

- [ ] **The conditional null-model numbers need recomputing**: the adversarial verification used
      "sequences in the same library declared LTR/LINE with self-consistency ≥0.5" as the control pool,
      giving best=DNA in only 5/1079 = 0.46% for the EDTA pool and 2/811 = 0.25% for RM2
      (166x / 338x enrichment). But that was computed with the **summing** version of `top_hit()`, and
      before submission it must be recomputed under the single-HSP convention. The direction will not
      change. (The second fix of 2026-08-14 touched only the report columns `best_aln`/`best_ident`;
      `best_gold` did not change in a single row, so what still needs recomputing is the pre-08-14
      summing **selection** convention.)
- [ ] Figures (case figure, 4 panels: length distribution + prior lines / the four triage buckets /
      the accounting for three filtering options / generalization across all species)
- [ ] Generalize to RM2's tRNA/snRNA (reproduced in 4 of 5 species; one rice "tRNA" has an N50 of
      48,358 bp).
      ★ Note that the gold-standard libraries of maize and fruit fly contain 0 SINE entries, so this
      pipeline's guard aborts immediately; these two species need a different criterion (for example,
      looking instead at "what gold-standard class of any kind covers the sequences labelled SINE")
      and cannot simply be run as is.
- [ ] Clean up temporary directories: on qtp, `/tmp/claude_sine_verify_indep/` and
      `/tmp/{g,mg,gs,ms,...}.txt` (left behind by the verification subagent, not deleted);
      `~/tmp_sine_fix_20260814/` (the before/after comparison products from the 2026-08-14 code change,
      kept so the work can be re-checked; may be deleted once confirmed)

## 6. Directory

```
2_check_SINE/
├── README.md                      this file
├── 0_extract/  extract_sine.py    extract SINEs from the merged library
│              SINE_query.fa       152 entries
│              SINE_query.tsv      source / diagnostic label / subtype / length
├── 1_blastn/   run_blastn.sh      bidirectional blastn
│              db/                 makeblastdb products
│              SINE_vs_gold.m6     22,758 lines
│              gold_vs_SINE.m6     23,844 lines
│              columns.txt         m6 column names
├── 2_classify/ classify_sine.py   the two readings (3rd argument is the gold-standard library, for the SINE-count guard)
│              check_strict_regression.py  checks that "not one character of strict changed" when the criteria change (three layers)
│              bm_rlb_tier80.tsv   same convention as BM_RLB
│              coverage.tsv        per-entry coverage decomposition + buckets, 38 columns
│                                  ★ new columns are always appended at the end: best_gold_cov / best_gold_len /
│                                    gold_best_sine / gold_len / max_gold_cov /
│                                    gold_len_ratio / n_gold_sine_hits / gold_cov_tie /
│                                    bucket_strict / bucket_gold; not one old column deleted, renamed or moved
│              buckets.tsv         summarized by (judgement, source), judgement first, six bucket columns
│              threshold_sensitivity.tsv  judgement first, 0.30/0.50/0.70 for each of strict/gold
│              gold_cov_dist.tsv   five-number summary of max_gold_cov per source + median length ratio
│              classify.log_20260817  stdout of the most recent classification run (includes both triage counts)
└── 3_verify/   verify_sine.py     independent verification (**11 checks**, via a different implementation path)
                                   ★ 4_SINE_multispecies/0_bin/verify_sine.py is a symlink to it
```

~~The complete set of scripts and outputs from before the change is kept in the sibling directory
`2_check_SINE.bak_20260814/`~~ — **that directory has been cleaned up and the path no longer exists**
(confirmed by `ls` this session). The record is kept in order to preserve "what was changed at the
time", but **do not go there to fetch the old outputs any more**; the available rollback points are
now the single `*.bak_20260818` files in this directory.

## 7. Revision log, 2026-08-14 (after adversarial verification)

★ This section records the **five-bucket convention as it stood then**; the triage counts under the
current six-bucket convention are in §3.2, and the expansion itself is described in §8.

Four pieces of code were changed, all in `2_classify/classify_sine.py`; zebrafish was rerun on the
same `SINE_vs_gold.m6` (the md5 of the `0_extract` products is byte-identical to before the change;
blastn was not rerun).

| # | Change | Effect (out of 152 entries) |
|---|---|---|
| 1 | Abort with an error when the gold standard has 0 SINE entries (new third command-line argument) | zebrafish has 18 > 0, so **no change** to the results; maize/fruit fly were confirmed to trigger the abort (exit code 1, no outputs) |
| 2 | `floor = min(80, 0.5×qlen)` → two independent thresholds, `sine_bp ≥ 80` or `sine_frac ≥ cut` | at the primary cutoff of 0.50, **0 entries change bucket** (the two formulations are equivalent at that cutoff); 1 entry moves `B1→C` at the 0.70 level of the sensitivity table |
| 3 | `dom_class` ties explicitly resolved to non-SINE, new `dom_tie` column | 16 entries tie, **15 change verdict** (14 SINE→DNA, 1 LTR→DNA) |
| 4 | `best_aln`/`best_ident` switched to the values of the winning HSP itself | `best_aln` changed in **59 entries**, `best_ident` in **57**; `best_gold`/`best_class` unchanged |

Per-bucket counts (`buckets.tsv`) before = after, **byte-identical**; `bm_rlb_tier80.tsv` is likewise
unchanged (change 4 deliberately leaves the summing convention alone, see §4 item 1):

| Source | n | A_true_SINE | B1_chimeric | B2_overextended | C_mislabeled | D_unresolved |
|---|---|---|---|---|---|---|
| Repbase | 18 | 18 → 18 | 0 → 0 | 0 → 0 | 0 → 0 | 0 → 0 |
| Dfam | 15 | 14 → 14 | 0 → 0 | 0 → 0 | 0 → 0 | 1 → 1 |
| HiTE | 31 | 26 → 26 | 0 → 0 | 0 → 0 | 4 → 4 | 1 → 1 |
| EDTA | 40 | 4 → 4 | 21 → 21 | 2 → 2 | 11 → 11 | 2 → 2 |
| RM2 | 48 | 3 → 3 | 41 → 41 | 2 → 2 | 1 → 1 | 1 → 1 |

**The direction of the conclusion is unchanged**: the "SINEs" of EDTA 34/40 and RM2 44/48 are not
genuine SINEs; the base-fate decomposition (§3.1) and tier-80 (§3.4) are entirely untouched; the only
substantive change is that the control group's SINE counts under `dom_class` drop because the tie rule
was tightened (§3.3). `3_verify/verify_sine.py` was extended in step (new checks: best-HSP
traceability, recomputation of `dom_class`, gold-standard SINE set non-empty), and after rerunning
there were **0 failed checks**.
(★ Correction on review, 2026-08-18: this originally said "extended to 10 checks"; it is in fact
**11** — the 08-14 version of the script already had 11 `check()` calls. This round's three-species
rerun is still 11 checks with 0 failures, see §9.)

---

## 8. Revision log, 2026-08-17: triage expanded from five buckets to six (adding the gold-side frame of reference)

**Motivation**: the original criteria had only the query-side frame of reference and were structurally
blind to truncation — see §2.1. The LINE line (`5_check_LINE`) did this first, and this directory is
being brought into line with it.

**How** (all in `2_classify/classify_sine.py`):

| # | Change | Effect |
|---|---|---|
| 1 | Emit 10 new columns, among them the gold-side coverage `max_gold_cov`, **all appended at the end**; not one old column deleted, renamed or moved | existing downstream readers of `coverage.tsv` are unaffected |
| 2 | New `assign_gold()`: inserts `E_truncated` **before** A (`sine_frac ≥ 0.50` but `max_gold_cov < 0.50`); all other branches are character-for-character identical to `assign_strict()` | 4 zebrafish entries change verdict (Dfam 1, HiTE 2, RM2 1), see §3.2 |
| 3 | `bucket_strict` = the pre-change `assign()` copied verbatim; the `bucket` column is kept and always equals it | the baseline can be regression-tested; `check_strict_regression.py` checks exactly this |
| 4 | `buckets.tsv` / `threshold_sensitivity.tsv` restructured to be isomorphic to the LINE version (one extra `judgement` column, the two blocks coexisting) | ★ downstream must be updated in step, pitfall 13 |
| 5 | New `gold_cov_dist.tsv` | — |

**The direction of the conclusion is unchanged**: EDTA 34/40 and RM2 44/48 are still not genuine
SINEs; the base-fate decomposition (§3.1) and tier-80 (§3.4) have not moved by a single cell. All the
six-bucket scheme pulls out are those 4 control-group entries that "are SINEs but were built too
short".

## 9. Revision log, 2026-08-18: column-indexing bug in the verification script + three downstream updates

1. **Check 5 of `3_verify/verify_sine.py` (reconciling `buckets.tsv` against the summary of
   `coverage.tsv`) had its column access fixed.** It used to do `src = f[0]` (source by position) with
   the five bucket names hard-coded — and once `buckets.tsv` gained the `judgement` first column,
   `f[0]` returned `strict`/`gold`. Now:
   - both the source and the judgement block are **read by header**;
   - the bucket names are **taken live** from the `n_*` columns of the header, so adding a bucket
     upstream requires no change here;
   - the aggregation key changed from `source` to `(judgement, source)`, with the strict block checked
     against `bucket_strict` and the gold block against `bucket_gold` — **both blocks are checked**
     (had only strict been checked, not one of the six-segment numbers that actually go into the
     figure would ever have been verified);
   - on failure the mismatching details are printed, instead of just setting a boolean.
   **Measured this time** (three-species rerun, `3_verify/verify.log`): 11 checks, 0 failures; the
   number of values checked by check 5 = sources × 2 blocks × 6 buckets × 2 kinds (`n_` and `bp_`),
   i.e. 72 each for Arabidopsis and rice and 120 for zebrafish, with 0 mismatches. The other 10 checks
   match the old 08-14 log value for value.
   ★ **blastn was not rerun and classify was not rerun**; only verify was rerun.

2. **The main table of `4_SINE_multispecies/0_bin/summarize.py` switched to the gold six-segment
   convention**: `n_A_true_SINE` / `frac_A_true_SINE` are now counted from `bucket_gold`,
   `n_E_truncated` / `frac_E_truncated` were added, and the old five-segment convention is kept
   separately as `n_A_strict` / `frac_A_strict`. `summary_by_species.tsv` went from 20 to 24 columns,
   with numeric changes in only three zebrafish cells (Dfam 14→13, HiTE 26→24, RM2 3→2);
   `buckets_by_species.tsv` gained a `judgement` column and went from 11 to 22 data rows.

3. **`panel7()` in `3_plot/0_data/make_data.py` was pinned to `judgement=strict`**, so
   `p7_buckets.tsv` is byte-identical to before the change (the new six-segment data comes from `p10`,
   produced by a different script; see `3_plot/README.md` §3.4).

★ Two incidental findings, **not addressed in this round**, recorded here so they are not lost:
(a) the `dom_class` column of `p5_sine_lengths.tsv` has carried the old tie rule's values since 08-14,
    and only this rerun produced correct values (pitfall 16); (b) `d3_frac_A.tsv` and
    `FigS_SINE_across_species.*` under `4_SINE_multispecies/2_figure/` are still on the old convention
    (measured this time: zebrafish HiTE is still 26 / 0.839 in that table) and must be rerun before
    being cited (pitfall 17).
