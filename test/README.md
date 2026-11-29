# Analysis scripts for the RepLibBuilder manuscript

These scripts accompany the manuscript analyses archived with RepLibBuilder
v1.0.2. The experiments and figure numbering described below refer to that
version. The four-species RLB5 revision benchmark used the working source snapshot
identified by development commit `da4c4c6`. This directory contains the earlier analysis scripts.

Only code is kept here. Data products (RepeatMasker output, genome masks,
intermediate tables, figures) are not committed; see
[Inputs you must supply](#inputs-you-must-supply).

## Two analysis lines

| Directory | Experiment | Manuscript output |
|---|---|---|
| [`Model_Organism/`](Model_Organism/) | Five-species benchmark of RLB against HiTE, EDTA and RepeatModeler2 across five evaluation dimensions (A–E) | Benchmark composite figure; ablation supplementary figures S7/S8/S10; threshold figure S9; supplementary tables S1–S5 |
| [`Full_RLB/`](Full_RLB/) | Five-source integration (Repbase + Dfam + HiTE + EDTA + RepeatModeler2) on the same five species, and the SINE/LINE diagnostic analysis built on it | Namespace-convergence Sankey figure; zebrafish combined figure (panels A–G); LINE truncation figure (panels A–D) |

### How the two lines relate

The numbers never mix — every benchmark value in the paper comes from
`Model_Organism/Work/2_eval/`, and nothing from `Full_RLB/` feeds into it.

The *data*, however, flows one way. `Full_RLB/` reads from `Model_Organism/`;
`Model_Organism/` never reads from `Full_RLB/`:

- the three de novo sources entering the five-source integration are the raw tool
  outputs under `Model_Organism/<species>/{3_HiTE_mask,4_EDTA_mask,5_RM2_mask}/`
  (see the five `1_RLB/step1/step1_sh/run_evaluate.sh`)
- the Sankey figure traces those same raw outputs to get its left-hand,
  tool-native labels (`1_Sankey_diagram/1_trace/build_trace.py`)
- every gold-standard library used by the SINE and LINE diagnostics comes from
  `Model_Organism/<species>/TE_lib/Public/`

The two directories therefore have to travel together. `Full_RLB/` on its own
will fail at its first step.

## Reproduction order

**Benchmark line** — details and per-dimension notes in
[`Model_Organism/README.md`](Model_Organism/README.md):

```
<species>/1_Genome/normalized/      normalize the assembly (uppercase, 60 bp, chr* ids)
<species>/{3,4,5}_*_mask/1_*/       build the three de novo libraries
Repbase/                            prepare the gold-standard library
<species>/TE_lib/                   RLB step 1 (evaluate) and step 2 (build), four variants
<species>/RM/                       mask the genome with each of the eight libraries
Work/2_eval/0_threshold_select/     choose the shared clustering threshold T*
Work/2_eval/{1_evalA .. 5_evalE}/   the five evaluation dimensions
Work/2_eval/9_main_figure/          assemble the composite figure
Work/2_eval/9_si_figures/           assemble the supplementary figures
Work/3_filter_length/               length-based false-positive study
```

**Five-source line** — the Chinese `Full_RLB/README.md` is the authoritative
walk-through (counts per source, Dfam partition checks, Repbase merge policy):

```
0_check/check_dfam.sh               verify the Dfam partitions are in place first
<species>/1_RLB/step1/               five-source RLB step 1
<species>/1_RLB/step2/               RLB step 2
0_check/check_result.sh             verify source counts and final composition
1_Sankey_diagram/                   1_trace -> 2_aggregate -> 3_figure
2_check_SINE/ + 4_SINE_multispecies/  SINE diagnostics (prototype, then five species)
5_check_LINE/                       LINE diagnostics (five species)
3_plot/ and 6_plot_LINE/            the two composite figures
```

## Inputs you must supply

Five things are needed that are not, and mostly cannot be, distributed here.

1. **Reference genomes**, all publicly available from NCBI:

   | Species | Strain / cultivar | Assembly | Accession |
   |---|---|---|---|
   | *A. thaliana* | Col-0 | TAIR10.1 | `GCF_000001735.4` |
   | *O. sativa* | Nipponbare | AGIS1.0 / T2T-NIP | `GCF_034140825.1` |
   | *Z. mays* | Mo17 | Zm-Mo17-CAU-T2T | `GCA_022117705.1` |
   | *D. melanogaster* | Canton S | ASM4877213v1 (Dm.nT2T) | `GCA_048772135.1` |
   | *D. rerio* | Tuebingen | GRCz12tu | `GCF_049306965.1` |

   The fruit fly assembly is the Canton S near-complete T2T assembly, not the
   ISO-1 reference; the maize assembly is Mo17, not B73.

2. **Repbase.** Required by the gold-standard preparation and by the five-source
   integration. Repbase has required a paid GIRI subscription since 2019 and is
   not redistributed here or by RepLibBuilder. The scripts under
   `Model_Organism/Repbase/` only rewrite FASTA headers — no Repbase sequence is
   embedded in any script.
3. **Dfam FamDB.** Needed for the five-source line. `Full_RLB/README.md` section 4
   lists the partition each species falls in and gives two acceptance checks —
   read it, because famdb fails silently when a partition is missing and RLB will
   happily produce a "five-source" library with only four sources in it.
4. **The three de novo libraries.** Deposited with the paper, so you can skip the
   expensive build step. Regenerating them from scratch takes days of compute.
5. **RepeatMasker genome annotations.** Several hundred GB of `.out`/`.align`
   files. Not redistributable at that size; the masking scripts under
   `<species>/RM/` regenerate them.

## Software versions used

| Tool | Version | | Tool | Version |
|---|---|---|---|---|
| EDTA | 2.2.2 | | TEsorter | 1.5.1 |
| HiTE | 3.3.2 | | REXdb | viridiplantae_v3.0 / metazoa_v3.1 |
| RepeatModeler2 | 2.0.7 | | CD-HIT | 4.8.1 |
| RepeatMasker | 4.2.1 | | BLAST+ | 2.16.0 |
| Repbase | 30.07 | | Dfam | 3.9 (famdb 2.0.5) |

Dfam must be 3.x. RepLibBuilder bundles famdb 2.0.5, which reads FamDB format
major version 2; Dfam 4.0 moved to format 3.0.0 and cannot be read.

---

## Before you run anything

- **Paths are absolute and point at the author's server.** Every script hard-codes
  `/data02/xiangyunpeng/Project/Biotools/...`. Rewrite the path block at the top
  of a script before running it. This is deliberate: the scripts are kept exactly
  as they were run, so that any number in the paper can be traced to the code
  that produced it.
- **Some directories contain symbolic links.** `4_SINE_multispecies/0_bin/` links
  to `2_check_SINE/`, and `6_plot_LINE/1_figure/` links to `3_plot/1_figure/`, so
  that the multi-species runs use byte-identical criteria. Git preserves these.
  If you unpack an archive, use `tar` rather than `zip` and check with
  `ls -l` that they are still links — if they have been dereferenced into copies,
  the guarantee that both lines share one criterion is silently lost.
- **RLB step 1 clears its own output directory.** `run_step1_*.sh` begins with
  `rm -rf` on the `with_repair` directory. This is required (TEsorter reuses a
  stale hmmscan domtbl otherwise), but it means pointing the script at a
  directory that already holds something else will delete it.
- **Dimension A has two generations, and only the newer one is valid.**
  Use `Work/2_eval/1_evalA/redo_flynn/`, which follows Flynn et al. 2020 by
  masking the *test* library with the *gold* library as `-lib`. The earlier
  direction (test library as `-lib`, gold as query) cannot express the Perfect
  mutual-coverage test at all; its scripts have been left out of this repository.
  Two consequences to be aware of:
  - `1_evalA/4_summary_table/{make_table_dimA.py,verify_dimA.py}` still default to
    the old `2_score/` location. Point them at `redo_flynn/2_score/` before use.
  - `0_threshold_select/run_all.sh` lines 37 and 41 call two omitted dimension-A
    scripts. The current threshold analysis is
    `0_threshold_select/redo_flynn_Tstar/` (`run_Tstar_flynn.sh` then
    `score_Tstar.py`); the rest of `run_all.sh`, which covers the dimension-D
    side, is unaffected.
- **The ablation factor is stratified vs. non-stratified clustering**, not
  clustering vs. no clustering. The `*_nocluster` variants are built with
  `build --no_stratify`, which still runs CD-HIT — it just does not split into
  per-class buckets first. See `<species>/TE_lib/RLB/libs/*/make_*.sh`.

## What was left out

Scripts superseded by a later revision, duplicate copies, and one-off helpers
were not committed — roughly 60 files. They remain on the author's server. The
main groups are: the pre-standardization masking round under
`<species>/{3,4,5}_*_mask/2_mask/`, the single-species pilot under
`Arabidopsis_thaliana/evaluate/` (superseded by the five-species `Work/2_eval/`),
the deprecated dimension-A scripts described above, and four stray copies at the
root of `1_Sankey_diagram/` that duplicate `2_aggregate/`.

`Full_RLB/_archive_not_in_manuscript_20260818/` holds analyses that did not make it into the
manuscript. Two are kept because the main text still cites them: the
library-containment check (`7_containment_LINE/`), and the cross-species SINE
figure directory, whose README records the only statement of why a 600 bp SINE
length prior cannot be drawn across species.

## Language

The step-by-step method notes inside each analysis directory are in Chinese.
They are the working record — criteria, parameter choices, and the pitfalls hit
along the way — and are kept because the reasoning behind a threshold is often
recorded nowhere else. This file and `Model_Organism/README.md` are the English
entry points.
