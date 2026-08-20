# Five-species benchmark

RLB compared against the three de novo tools it integrates — HiTE, EDTA and
RepeatModeler2 — on five model genomes, across five evaluation dimensions.

The design question is whether integration beats both any single tool and a
naive merge. Three of the five dimensions deliberately reuse the benchmarks
published with the tools being compared, so the comparison cannot be accused of
using a metric of our own choosing.

## Species

| Species | Strain | Assembly | TEsorter `-db` | Gold-standard library |
|---|---|---|---|---|
| *Arabidopsis thaliana* | Col-0 | `GCF_000001735.4` | `rexdb-plant` | TAIR10_TE (arabidopsis.org) |
| *Oryza sativa* | Nipponbare | `GCF_034140825.1` | `rexdb-plant` | rice7.0.0.liban (riceTElib) |
| *Zea mays* | Mo17 | `GCA_022117705.1` | `rexdb-plant` | Corn_TE02052020 (MTEC) |
| *Drosophila melanogaster* | Canton S | `GCA_048772135.1` | `rexdb-metazoa` | MCTE |
| *Danio rerio* | Tuebingen | `GCF_049306965.1` | `rexdb-metazoa` | Repbase 30.07, zebrafish subset |

Two things about this table matter more than they look:

- **`-db` must match the kingdom.** TEsorter does not complain when given the
  wrong one; it just misclassifies systematically.
- **The zebrafish gold standard is the weak one** — a Repbase subset rather than
  a purpose-built community library. Its dimension-A scores carry correspondingly
  less weight.

The gold-standard libraries are used **only for evaluation**. They are never fed
to RLB: the single-tool baselines and the naive merge see only the three de novo
libraries, so giving RLB extra curated input would make the comparison unfair.

## Libraries compared

Eight libraries are built per species and each is used to mask the genome:

| Library | What it is |
|---|---|
| Public | the gold standard, as a reference ceiling — not a competitor |
| HiTE, EDTA, RM2 | the three single-tool baselines |
| `repair_cluster` | **RLB-full**, the main result |
| `repair_nocluster` | TEsorter repair, non-stratified clustering |
| `norepair_cluster` | no repair, stratified clustering |
| `norepair_nocluster` | neither — the most naive baseline |

The last four form a 2x2 ablation. Note what the second factor actually is:
**stratified vs. non-stratified clustering**, not clustering vs. none. The
`*_nocluster` variants run `build --no_stratify`, which still performs CD-HIT —
it simply does not split into per-class buckets first (see
`<species>/TE_lib/RLB/libs/*/make_*.sh`). Descriptions of these variants as
"without clustering" are inaccurate.

All eight are clustered at the shared threshold T\* = `c 0.8 / aL 0.8 / aS 0.8`,
selected once across all five species in `Work/2_eval/0_threshold_select/`
rather than tuned per species.

## The five dimensions

| Dim | Question | Benchmark followed | Directory |
|---|---|---|---|
| A | Are the gold families recovered? (Perfect / Good / Present / Not_found) | RepeatModeler2, Flynn et al. 2020 | `Work/2_eval/1_evalA/redo_flynn/` |
| B | Base-level annotation accuracy (Sensitivity, Precision, F1, ...) | EDTA, Ou et al. 2019 (`lib-test.pl`) | `Work/2_eval/2_evalB/` |
| C | Classification correctness and family matching (tier-80) | — | `Work/2_eval/3_evalC/` |
| D | Library efficiency (size, redundancy, genome coverage, Unknown %) | — | `Work/2_eval/4_evalD/` |
| E | Element-level reciprocal recovery | HiTE, Hu et al. 2024 | `Work/2_eval/5_evalE/` |

Dimensions A, B and D are cheap to recompute from existing masks; B and E both
consume the RepeatMasker output produced under `<species>/RM/`, so E costs
almost nothing once B has run.

**Dimension A has two generations and only the second is valid.** The current one
is `1_evalA/redo_flynn/`, which masks the *test* library using the *gold* library
as `-lib` — the only direction in which the Perfect mutual-coverage test can be
computed at all. The earlier direction was the reverse, and the scripts for it
are not in this repository. Two loose ends remain: the Table S2 scripts
(`1_evalA/4_summary_table/`) still default to the old `2_score/` path, and
`0_threshold_select/run_all.sh` lines 37 and 41 call two of the omitted scripts.
Use `0_threshold_select/redo_flynn_Tstar/` for the threshold analysis instead.

## Pipeline

```
<species>/1_Genome/normalized/       uppercase, 60 bp wrap, chromosome ids -> chr*
<species>/3_HiTE_mask/1_HiTE/        HiTE          --plant {1|0} --annotate 1 --domain 1 --miu 1.3e-08
<species>/4_EDTA_mask/1_EDTA/        EDTA          --species others --anno 1
<species>/5_RM2_mask/1_RM2/          BuildDatabase, then RepeatModeler -LTRStruct
Repbase/                             build the gold-standard library
<species>/TE_lib/run_normalize_*.sh  standardize labels across all libraries
<species>/TE_lib/RLB/step1/          RLB evaluate: diagnose, score, repair, pool
<species>/TE_lib/RLB/step2/          RLB build: filter, then stratified CD-HIT
<species>/TE_lib/RLB/libs/           materialize the four ablation variants
<species>/RM/{1..8}_*/               RepeatMasker with each of the eight libraries
Work/collect_RLB_masks_to_1_TE_lib.sh  gather the .out files for evaluation
Work/2_eval/                         the five dimensions, then figures and tables
Work/3_filter_length/                length-based false-positive study
```

`EDTA --species others` is used for every species, rice and maize included, so
that all three tools run without species-specific prior libraries.

Versions: EDTA 2.2.2, HiTE 3.3.2, RepeatModeler2 2.0.7, RepeatMasker 4.2.1,
TEsorter 1.5.1 (REXdb viridiplantae_v3.0 / metazoa_v3.1), CD-HIT 4.8.1,
BLAST+ 2.16.0, Repbase 30.07, Dfam 3.9.

RepeatMasker settings are identical across all five species and all eight
libraries — `-engine ncbi -pa 4 -s -gff -alignments -poly -html -xsmall` — which
is what makes the eight columns comparable.

## Figures and tables

| Output | Produced by |
|---|---|
| Benchmark composite figure (4 rows: BM_RM2 / BM_EDTA / BM_HiTE / BM_RLB) | `Work/2_eval/9_main_figure/` |
| Ablation figures S7 (dim A), S8 (dim B), S10 (dim C) | `Work/2_eval/9_si_figures/` |
| Threshold figure S9 | `Work/2_eval/9_si_figures/make_si_tstar_merged.py` |
| Tables S1–S5 (dimensions D, A, B, E, C in that order) | each dimension's `*_summary_table/` |

Every `*_summary_table/` directory pairs a `make_table_*.py` with a
`verify_*.py` that re-derives the printed values from the source TSVs
independently. The `check_*.py` and `verify_*.py` scripts throughout this tree
are part of the record, not scaffolding.

## Known gaps

- **The zebrafish build scripts were not preserved.** `Danio_rerio/` has its `RM/`
  and `TE_lib/` scripts, but the genome normalization and the three de novo build
  scripts are gone; the libraries themselves survive and are deposited with the
  paper. The other four species document the identical procedure — note only that
  zebrafish takes `--plant 0` and `rexdb-metazoa`.
- **`Work/cp_data.sh` misses maize without saying so.** It builds the
  RepeatMasker output path as `<species>.fa.out`, but the maize genome file is
  `Zea_mays_normalized.fa`, so that `.out` is never found and the script only
  prints a warning and carries on. `collect_RLB_masks_to_1_TE_lib.sh` is the one
  actually used to gather the masks.

## Pitfalls recorded during the work

1. `-db` must match plant vs. animal (above). Silent failure mode.
2. Never feed Repbase or Dfam to RLB in this benchmark — fairness (above).
3. Clear `step1/with_repair/` before re-running `evaluate`. TEsorter reuses an
   existing hmmscan domtbl and errors out when it no longer matches the input.
4. When adding `EDTA_`/`HiTE_`/`RM2_` prefixes before merging, use `awk`, not
   `sed`. `awk` terminates every line, so a file whose last line lacks a newline
   cannot glue the next header onto the preceding sequence. Verify by checking
   that the merged header count equals the sum of the three inputs.
5. Do not pass `-m` to `build`. Its built-in mapping dictionary is the correct one.
6. `build` sorts into eight TE buckets and passes non-TE sequences (satellites,
   simple repeats, tRNA/rRNA/snRNA) through unclustered.
