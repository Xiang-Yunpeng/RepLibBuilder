# 4_SINE_multispecies — cross-species replication of the SINE-label comparison against the gold standard (HiTE is the focus)

**What was done**: the whole workflow of `2_check_SINE` (which only covered zebrafish) was carried over unchanged to five model species,
judging entry by entry whether the sequences each source labels `SINE` really are SINE. **The focus is HiTE's accuracy.**

**Date**: 2026-08-14  **Environment**: BLAST+ 2.12.0+ (`/usr/bin`) + conda base python 3.12.2 (with scipy)

**Conclusion in one sentence**: HiTE's SINE-labelled entries are consistently accurate across the three evaluable species
(85.7% / 73.3% / 83.9% judged true SINE), while **every mislabelling comes from HiTE's TIR module** (7 of 11 TIR entries are outright wrong,
0 of 57 Non_LTR entries), which is a concrete defect that can be traced to a module rather than diffuse noise.

---

## 1. How to reproduce

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base

D=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/4_SINE_multispecies

bash    $D/0_bin/check_blastn_params.sh                  # first verify the blastn parameters are word-for-word identical to 2_check_SINE
bash    $D/0_bin/run_all.sh                              # run all five species; run_all.sh Rice Zebrafish also works
python3 $D/0_bin/summarize.py $D/0_bin/species.tsv $D $D/6_summary
python3 $D/0_bin/hite_module_test.py $D/6_summary/hite_by_module.tsv $D/6_summary/hite_module_test.txt
```

The mapping between species, merged library and gold standard is written in `0_bin/species.tsv` (to change species, change only that table).
The full run log for each species is in `<species_dir>/run.log`, and the independent verification log in `<species_dir>/3_verify/verify.log`.

### The scripts are symlinks, not copies

`extract_sine.py` / `classify_sine.py` / `verify_sine.py` under `0_bin/` are all **symlinks** pointing into
`../../2_check_SINE/`; not one line of them was modified here, and any change in `2_check_SINE` propagates here automatically.

Only `run_blastn.sh` is this directory's own copy — the original hard-coded three paths inside the script, which made it impossible to reuse across species.
The new version replaces just those three paths with command-line arguments; the `blastn` / `makeblastdb` parameter lines keep even their variable names untouched,
and `check_blastn_params.sh` was written to diff the parameter blocks of the two scripts (zero differences in practice),
so "the parameters were copied verbatim" is verifiable rather than a verbal promise.

### Verifications already run

| Verification | Result |
|---|---|
| `check_blastn_params.sh` | OK, the parameter block is word-for-word identical to `2_check_SINE/1_blastn/run_blastn.sh` |
| `verify_sine.py` (10 items) Arabidopsis / rice / zebrafish | failures **0 / 0 / 0** |
| zebrafish **re-run** in this directory (including a fresh blastn) diffed against the `2_check_SINE` products | 8 files **byte-for-byte identical** (`SINE_query.fa/tsv`, the two `.m6`, `coverage/buckets/bm_rlb_tier80/threshold_sensitivity`) |
| md5 of the five gold-standard libraries | matches the record handed over with the task |

The zebrafish row is this directory's hardest piece of reproducibility evidence: new directory, rebuilt database, blastn re-run, and 22,758 m6 lines reproduced byte for byte.

---

## 2. Criteria

The criteria are inherited wholesale from `2_check_SINE` and **are not restated here**; see §2 and §4 of `../2_check_SINE/README.md`.
Only three things that arise once you go cross-species are worth mentioning:

1. **Guard**: the third argument of `classify_sine.py` is the gold-standard library, so that it can count how many of its entries have class SINE;
   **if that count is 0 it exits with code 1 and produces no results at all**. Maize and fruit fly trigger it in practice (see §3.1).
2. **The Arabidopsis gold-standard headers carry a suffix after a space** (`>ID#class strand=+ loc=… len=… bp`).
   All three scripts take the ID via `line[1:].split()[0]`, and blastn's `sseqid` is likewise truncated at the first whitespace,
   so this pitfall is already covered and needs no extra handling — but do not touch those few places when editing the scripts.
3. **The rice gold standard has only one SINE label, `SINE/Unknown`**, with no subtypes, so rice cannot support a subtype-level comparison.

The convention for the three-way base decomposition in the summary table `summary_by_species.tsv` (same as `2_check_SINE` §3.1; the three sum to 1):

- `sine_cov_frac` = Σ`sine_bp` / Σ`qlen`  covered by gold-standard **SINE**
- `nonsine_cov_frac` = Σ(`any_bp`−`sine_bp`) / Σ`qlen`  covered only by gold-standard **non-SINE**
- `unassigned_frac` = Σ(`qlen`−`any_bp`) / Σ`qlen`  no assignment at all in the gold standard

---

## 3. Results

### 3.1 Which species can be done and which cannot (honesty item number one)

| Species | Gold-standard library | Total entries | Gold SINE | Evaluable | Query set (entries labelled SINE in the merged library) |
|---|---|---|---|---|---|
| Arabidopsis | `TAIR10_TE_renamed.normalized.fa` | 31,189 | **522** | Yes | 43 (Repbase 30 / Dfam 6 / HiTE 7) |
| Rice | `rice7.0.0.liban.normalized.fa` | 2,627 | **239** | Yes | 69 (Repbase 23 / Dfam 16 / HiTE 30) |
| Zebrafish | `Repbase_zebra_fixed.normalized.fa` | 2,641 | **18** | Yes | 152 (Repbase 18 / Dfam 15 / HiTE 31 / EDTA 40 / RM2 48) |
| Maize | `Corn_TE02052020.normalized.fa` | 1,477 | **0** | **No** | 81 (Repbase 67 / Dfam 7 / HiTE 7) |
| Fruit fly | `MCTE_renamed.normalized.fa` | 165 | **0** | **No** | 1 (1 Dfam entry, 121 bp) |

Maize and fruit fly **were run through all the same** so that the guard would actually fire and leave a record (`4_Corn/run.log`, `5_Fruitfly/run.log`):

```
Gold-standard library: 1477 entries, of which 0 have class SINE
Error: the gold-standard library contains no entry with class SINE, so the triage criteria of this pipeline do not hold.
       Running anyway would call every query sequence C_mislabeled, when the real reason is merely that the gold standard
       has no SINE category at all (the maize and fruit fly gold-standard libraries have exactly 0). Aborted, no results produced.
classify_sine.py exit code: 1
```

These two species do have products under `0_extract/` and `1_blastn/` (maize `SINE_vs_gold.m6` has 107 lines,
fruit fly **0 lines** — that single Dfam SINE entry gets zero hits against the 165-entry fruit fly gold standard);
only `2_classify/` is empty. **"Not evaluable" is a result of this round, not missing data.**
In the summary table every gold-standard-dependent column for these two species is written `NA`, never 0.

**EDTA / RM2 output 0 SINE entries in four species, and that is a genuine 0, not an absence** (both were verified to have taken part in the merged library):

| Species | Repbase | Dfam | HiTE | EDTA | RM2 |
|---|---|---|---|---|---|
| Arabidopsis | 1240 entries / SINE 30 | 409 / 6 | 562 / 7 | 897 / **0** | 593 / **0** |
| Rice | 3692 / 23 | 1774 / 16 | 3070 / 30 | 9652 / **0** | 1933 / **0** |
| Maize | 6660 / 67 | 721 / 7 | 5861 / 7 | 19181 / **0** | 1896 / **0** |
| Fruit fly | 395 / **0** | 958 / 1 | 279 / **0** | 600 / **0** | 367 / **0** |
| Zebrafish | 2641 / 18 | 1960 / 15 | 4029 / 31 | 8031 / 40 | 2666 / 48 |

So the conclusion in `2_check_SINE` that "EDTA/RM2 mislabel SINE on a large scale" **rests on evidence from a single species, zebrafish**;
this round failed to extend it to a second species — not for want of trying, but because these two tools simply do not output anything in the SINE class in the other four species.

### 3.2 HiTE's accuracy (the main result)

| Species | n | A_true SINE | A fraction | B2_boundary over-extension | C_outright mislabelled | D_no assignment | `sine_cov_frac` | Median length | Small sample |
|---|---|---|---|---|---|---|---|---|---|
| Arabidopsis | 7 | 6 | **0.857** | 0 | **0** | 1 | 0.855 | 187 bp | **Yes (n=7)** |
| Rice | 30 | 22 | **0.733** | 2 | **3** | 3 | 0.720 | 206.5 bp | No |
| Zebrafish | 31 | 26 | **0.839** | 0 | **4** | 1 | 0.767 | 277 bp | No |

- All three species land consistently in 0.73–0.86, and **no species shows anything like the collapse of zebrafish EDTA (0.100) / RM2 (0.062)**.
- The base level points the same way: 72%–86% of bases are covered by gold-standard SINE, with only 6%–15% unassigned.
- Lengths are normal too: medians of 187–277 bp, the same order of magnitude as the gold-standard SINE (Arabidopsis mean 165.8, rice 239.6, zebrafish 350.3);
  compare zebrafish EDTA's median of 2,321 bp and RM2's 3,322 bp.
- Threshold sensitivity: across the three settings (0.30/0.50/0.70) in `threshold_sensitivity.tsv`, HiTE's C counts
  (0 / 3 / 4) **do not move by a single entry**, and the A counts shift by ≤1. The conclusion does not depend on the cutoff.

★ **Arabidopsis has only 7 entries, too few to carry a strong claim**; the `small_sample` column of the summary table is already set to YES.
The Arabidopsis row can only serve as corroboration that it "points the same way as rice and zebrafish"; it cannot be cited on its own.

### 3.3 ★ Every mislabelling comes from HiTE's TIR module (the most valuable finding of this round)

HiTE entry names carry the module that produced them (`HiTE_<diag_tag>_<module>_<index>#<class>`); broken out by module:

| Species | Module | n | A_true SINE | B2 | C_outright mislabelled | D |
|---|---|---|---|---|---|---|
| Arabidopsis | Denovo_Non_LTR | 1 | 1 | 0 | 0 | 0 |
| Arabidopsis | Homology_Non_LTR | 6 | 5 | 0 | 0 | 1 |
| Rice | Denovo_Non_LTR | 9 | 8 | 1 | 0 | 0 |
| Rice | Homology_Non_LTR | 18 | 14 | 1 | 0 | 3 |
| Rice | **TIR** | 3 | **0** | 0 | **3** | 0 |
| Zebrafish | Denovo_Non_LTR | 10 | 10 | 0 | 0 | 0 |
| Zebrafish | Homology_Non_LTR | 13 | 12 | 0 | 0 | 1 |
| Zebrafish | **TIR** | 8 | 4 | 0 | **4** | 0 |

In total: **7 of the 11 TIR-module entries are outright mislabelled; 0 of the 57 Non_LTR-module entries are**.
Fisher's exact test, two-sided p = 3.4e-07 (`6_summary/hite_module_test.txt`).

That is, HiTE has put the `SINE/tRNA` label on a batch of **terminal inverted repeat elements (TIR / DNA transposons)**:
the `dom_class` of all 3 rice C entries is `DNA` (`other_frac` 0.99–1.00),
and the 4 zebrafish C entries are `DNA` 2 / `LTR` 1 / `Unknown` 1.

★ Even the remaining 4 TIR entries called A are not clean: `TIR_551` (`sine_frac` 0.741), `TIR_292` (1.000) and
`TIR_809` (0.638) are all simultaneously **covered end to end by gold-standard DNA** (`dom_class=DNA`, `other_frac` 0.98–1.00);
only `TIR_873` is clean. So the accurate statement is "**the SINE labels produced by the TIR module are untrustworthy as a whole**",
not "TIR has a 64% error rate".

★ **This maps directly onto the blind spot in RLB's rules**: in all three species (plus maize), HiTE's SINE-labelled entries carry
the diagnostic tag `Exempted` **100% of the time** (7/7, 30/30, 31/31, maize 7/7). The exemption rule at `tesorter_scorer.py:389` reads
"a SINE/MITE under 1000 bp, with no domain but structurally legitimate" — and all 7 of these mislabelled TIR entries are ≤770 bp,
**falling squarely inside the exemption zone and being waved through unchanged**. This is the same phenomenon as `2_check_SINE` §3.5,
"the exemption rule actively waves short false SINE through"; this round extended it from one species to three,
**and localized which upstream module produced them**.

### 3.4 Control baselines: two species each carry a trap, so they cannot be cited directly

| Species | Source | n | A fraction | C | of which `dom_class=Unknown` |
|---|---|---|---|---|---|
| Arabidopsis | Repbase | 30 | **0.333** | 17 | **16** |
| Arabidopsis | Dfam | 6 | 0.667 | 1 | 0 |
| Rice | Repbase | 23 | 0.783 | 0 | 0 |
| Rice | Dfam | 16 | 0.750 | 0 | 0 |
| Zebrafish | Repbase | 18 | 1.000 | 0 | 0 |
| Zebrafish | Dfam | 15 | 0.933 | 0 | 0 |

**★ Trap one (Arabidopsis Repbase's 0.333 is spurious)**: of the 17 C entries, **16 belong to the SADHU family**
(`Sadhu1-1` … `Sadhu10-1`, 770–1000 bp). Checking `best_gold` one by one: they hit TAIR10's
`AT*TE*_SADHU#Unknown/Unknown` 100% of the time, with **ident 99.9–100.0, and SADHU in the name on both sides**.
In other words this is **one and the same family given a different class in two annotation systems** (Repbase calls it SINE, TAIR10 calls it Unknown),
not a mislabelling by Repbase. The criterion throws it into C only because C is defined as "no SINE component + ≥50% covered by gold-standard entries of any class",
and **when the gold-standard side says `Unknown`, C is no evidence of mislabelling**.
The newly added `n_C_dom_Unknown` column in the summary table exists precisely to flag this situation.
With those 16 discounted, Arabidopsis Repbase becomes 10 A out of 14 (0.714), which is the comparable baseline.
(Note that this column only catches the case where `dom_class` is exactly `Unknown`; it cannot catch a gold standard that labels the same family as, say, LINE — **it is a hint, not a criterion**.)

**★ Trap two (the base-level metrics for rice Dfam are distorted)**: for Dfam's 16 entries, `sine_cov_frac` is only 0.084 and
`unassigned_frac` reaches 0.910, yet the entry-level A fraction is 0.750. The reason is that 4 `D_unresolved` entries are
**11,202 / 6,906 / 4,900 / 2,241 bp** long, accounting for 91.5% of the 27,608 bp total of those 16 entries,
which drags every base-weighted metric off course. Base-level and entry-level must be read together; citing only one gives the opposite impression.
(Incidentally: Dfam labelling something `SINE/tRNA` while handing over an 11 kb entry is suspicious in itself, but there is no such thing in the gold standard, so it can only be recorded as D.)

**★ The three species' controls are of different natures and this must be spelled out when citing them**:

| Species | Relation between the gold standard and the merged library's Repbase | What Repbase can serve as |
|---|---|---|
| Arabidopsis | **Separate files**: TAIR10 uses `AT*TE*` naming, the merged library's Repbase uses Repbase family names, intersection of full IDs **0** | a clean independent positive control (but discount SADHU first) |
| Rice | **Separate files**: the gold standard uses `Os####` naming, intersection of full IDs **0** | a clean independent positive control |
| Zebrafish | **Literally the same file**: 2,641 entries against 2,641, with **2,613** full IDs in common | **a self-hit identity, usable only as a scale bar** |

So the question "how does HiTE compare against an independent positive control" **can only be answered by Arabidopsis and rice**:
in rice HiTE 0.733 vs Repbase 0.783 / Dfam 0.750, essentially level;
in Arabidopsis HiTE 0.857 vs Repbase (after discounting SADHU) 0.714 / Dfam 0.667, with HiTE actually higher — but n=7.

### 3.5 Where the bases go (cross-species version, same convention as `2_check_SINE` §3.1)

| Species | Source | n | Total bp | Covered by gold SINE | Covered only by non-SINE | No assignment at all |
|---|---|---|---|---|---|---|
| Arabidopsis | Repbase | 30 | 18,385 | 18.9% | 76.7% | 4.4% |
| Arabidopsis | Dfam | 6 | 6,553 | 20.8% | 76.6% | 2.6% |
| Arabidopsis | **HiTE** | 7 | 1,523 | **85.5%** | **0.0%** | 14.5% |
| Rice | Repbase | 23 | 4,690 | 71.1% | 2.5% | 26.4% |
| Rice | Dfam | 16 | 27,608 | 8.4% | 0.6% | 91.0% |
| Rice | **HiTE** | 30 | 8,047 | **72.0%** | 13.7% | 14.3% |
| Zebrafish | Repbase | 18 | 6,306 | 100.0% | 0.0% | 0.0% |
| Zebrafish | Dfam | 15 | 4,917 | 91.4% | 1.0% | 7.6% |
| Zebrafish | **HiTE** | 31 | 9,724 | **76.7%** | 17.0% | 6.3% |
| Zebrafish | EDTA | 40 | 126,254 | 7.3% | 79.2% | 13.5% |
| Zebrafish | RM2 | 48 | 184,526 | 8.9% | 79.6% | 11.6% |

The 76% in the two Arabidopsis Repbase/Dfam rows is trap one of §3.4 (SADHU landing on `Unknown/Unknown`),
and the 91% in the rice Dfam row is trap two (the 4 over-long entries). **This table must not be cited apart from §3.4.**

---

## 4. Pitfalls

1. **★ `C_mislabeled` does not mean "labelled wrongly"**. Its definition is only "no SINE component + the bulk of it covered by some gold-standard class".
   If the gold-standard side says `Unknown` (Arabidopsis SADHU, 16 entries) or the two annotation systems simply disagree on the class of the same family,
   C can only be read as "the gold standard did not label it SINE". Before reading C, look at `n_C_dom_Unknown` and at the per-entry `best_gold`.
2. **★ Base-level metrics are dominated by long sequences**. Among rice Dfam's 16 entries, 4 over-long ones account for 91.5% of the bases,
   and `sine_cov_frac` 0.084 points the opposite way from the entry-level A fraction of 0.750. Both conventions must be written out side by side.
3. **★ Repbase is of a different nature in each of the three species** (last table of §3.4); zebrafish is a self-hit, so do not line the three up as the same kind of control in the main text.
4. **`dom_class` must be used with care in Arabidopsis**. Of the 43 Arabidopsis entries, **12 are ties**, and a tie is always resolved as non-SINE (the conservative rule),
   so Arabidopsis `n_dom_SINE` runs low across the board (Repbase 4 / Dfam 1 / HiTE 3);
   the reason it is low is cross-class homology between SINE and RC/DNA in the gold standard plus the conservative rule, not that these sequences are not SINE.
   Triage still uses `sine_frac` bucketing as the primary criterion.
5. **Maize and fruit fly cannot be worked around by "swapping SINE for another class"**. That the gold standard has no SINE category is a fact about the annotation system;
   evaluating them requires a separate criterion (see §5). The `2_classify/` directory of these two species is empty — do not mistake it for a failed run.
6. **The single fruit fly Dfam SINE gets zero hits**, so `SINE_vs_gold.m6` has 0 lines. This is not a crash.
7. The pitfalls in the `2_check_SINE` README (the summing convention, Repbase/Dfam not being independent controls, blastn stripping X characters,
   the Satellite convention gap between `bm_rlb_tier80` and evalC, the tie rule) are **all inherited** and not repeated here; read that document before starting.
8. The RM scripts under `Model_Organism` use the old path without `.bak`, and that path no longer exists — always use the `.bak_20260702` copy.

---

## 5. To do

- [ ] **The conditional null-model numbers need recomputing** (inherited from `2_check_SINE` §5): the enrichment folds of EDTA 5/1079 and RM2 2/811
      are still computed under the summed `top_hit()` selection convention, and must be recomputed under the single-HSP convention before submission. This round did not touch `best_gold`,
      so that item still stands.
- [ ] **Maize and fruit fly need a separate criterion**. A workable direction: both species already have products under `1_blastn/`
      (maize, a 107-line m6); switch to asking "what do the gold standard's classes cover the SINE-labelled sequences with, whatever the class",
      i.e. use only `dom_class` plus the coverage decomposition, without `sine_frac` bucketing. ★ Check with the main line before starting,
      because the quantity that yields is **not comparable** to the A fraction in this table and must not be mixed into the same column.
- [ ] **Figures** (inherited): a four-panel case figure; what this round adds as figure material is the module attribution of §3.3 (TIR vs Non_LTR).
- [ ] If an issue is to be filed with HiTE or this is to go into the Discussion: we need to go back to HiTE's raw output and confirm what label these `TIR_*` entries
      carry in HiTE's own classification (this round looked only at the normalized labels in the RLB merged library).
- [ ] Arabidopsis HiTE n=7 and Dfam n=6 are too small a sample; strengthening the conclusion would require additional species,
      but the candidates are limited by the requirement that the gold standard must have a SINE category (see §3.1).

---

## 6. Directory

```
4_SINE_multispecies/
├── README.md
├── 0_bin/
│   ├── extract_sine.py   -> ../../2_check_SINE/0_extract/extract_sine.py    (symlink)
│   ├── classify_sine.py  -> ../../2_check_SINE/2_classify/classify_sine.py  (symlink)
│   ├── verify_sine.py    -> ../../2_check_SINE/3_verify/verify_sine.py      (symlink)
│   ├── run_blastn.sh             parameterized bidirectional blastn (parameters word-for-word as in the original)
│   ├── check_blastn_params.sh    the automated verification of that claim
│   ├── run_species.sh            four-step driver for one species
│   ├── run_all.sh                batch run driven by species.tsv
│   ├── species.tsv               species / directory / merged library / gold standard / note
│   ├── summarize.py              cross-species summary
│   └── hite_module_test.py       Fisher test for the HiTE module attribution
├── 1_Arabidopsis/    0_extract/ 1_blastn/ 2_classify/ 3_verify/ run.log
├── 2_Rice/           same as above
├── 3_Zebrafish/      same as above (byte-for-byte identical to 2_check_SINE)
├── 4_Corn/           2_classify/ is empty -- guard aborted, not evaluable
├── 5_Fruitfly/       same as above
└── 6_summary/
    ├── summary_by_species.tsv    main table, 25 rows = 5 species x 5 sources
    ├── buckets_by_species.tsv    bucket counts of the three evaluable species, concatenated
    ├── hite_by_module.tsv        bucket counts for HiTE split by producing module
    └── hite_module_test.txt      Fisher test output
```

The columns of `summary_by_species.tsv`: `species / gold_total / gold_sine_n / evaluable / source /
n_sine_seqs / small_sample / median_len / bp_total / n_A_true_SINE / frac_A_true_SINE /
sine_cov_frac / nonsine_cov_frac / unassigned_frac / n_C_mislabeled / n_C_dom_Unknown /
n_dom_SINE / n_tier80_partner / n_tier80_gold_SINE / note`.

Three conventions for reading the table:
in rows with `evaluable=NO`, every gold-standard-dependent column is `NA` (**not 0**);
a row with `n_sine_seqs=0` means the tool did take part in the merged library but output not one SINE (**that is a genuine 0**);
`small_sample=YES` means n < 20 for that row, too few to carry a claim on its own.

---

★ Correction 2026-08-15: the statement in the note column that Repbase is "a clean independent positive control" is withdrawn; see CORRECTION_control_library_independence_20260815.md in this directory.
