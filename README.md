<p align="center">
  <img src="docs/img/RLB_logo.png" alt="RepLibBuilder logo" width="150">
</p>

<h1 align="center">RepLibBuilder</h1>

<p align="center">
  <b>Automated construction, evaluation, and refinement of species-specific repeat libraries.</b>
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.21473020"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.21473020.svg" alt="DOI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT"></a>
  <img src="https://img.shields.io/badge/version-v1.1.0-blue.svg" alt="Version v1.1.0">
</p>

RepLibBuilder integrates transposable element libraries from Repbase, Dfam, HiTE,
EDTA and RepeatModeler2. It standardizes classification labels, diagnoses eligible
records with TEsorter, and reduces sequence redundancy before genome masking.

**Changes in v1.1.0** include automatic selection of the FamDB reader for Dfam
3.9 or 4.0 and TEsorter diagnosis of included uncurated Dfam families by default.
Curated Dfam remains the default input scope. The built-in dictionary now maps
the Repbase labels `Hero` to `LINE/R2-Hero` and `Mariner/Tc1` to `DNA/TcMar`.

---

## Table of contents

- [Key features](#key-features)
- [How it works](#how-it-works)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Step 1 — `evaluate`](#step-1--evaluate)
- [Step 2 — `build`](#step-2--build)
- [Diagnostic tags & scoring](#diagnostic-tags--scoring)
- [Stratified clustering & `--dedup_unknown`](#stratified-clustering--dedup_unknown)
- [Output layout](#output-layout)
- [The interactive HTML report](#the-interactive-html-report)
- [Input requirements](#input-requirements)
- [Repository layout](#repository-layout)
- [Citation](#citation)
- [License](#license)

---

## Key features

- **Universal standardization.** Chaotic raw headers from HiTE / EDTA / RM2 and public
  databases are rewritten into a single canonical `ID#Class/Superfamily` grammar via a
  customizable regex dictionary (`te_mapping_rules.tsv`).
- **Dual-engine diagnosis (Track A + Track B).** TEsorter classifications, including pass-2 similarity assignments,
  are used to confirm, correct or recover labels. Records without a classification row are
  assessed using their input label and length.
- **Active repair & tagging.** Every *de novo* sequence receives one of five biological
  diagnostic tags (`Confirmed`, `Corrected`, `Recovered`, `Exempted`, `Unverified`) that you
  can use to make informed filtering decisions in Step 2.
- **Interactive HTML report.** A single-page dashboard with per-tool confidence indices,
  tag distributions, N50 / length tables, and diagnostic radar charts.
- **Memory-safe filtering.** Streaming (generator-based) filtering with O(1) dictionary
  lookups, so genome-scale libraries can be cascaded through the filters without loading
  everything into RAM.
- **Stratified CD-HIT clustering.** Sequences are binned per TE class before clustering, which
  prevents chimeric consensus formation and lets you safely apply loose "80/80/80" thresholds.
- **Optional Unknown de-duplication.** An opt-in `cd-hit-est-2d` pass removes fully-Unknown
  consensus sequences already covered by a classified consensus, raising the classified share
  at near-zero cost.

---

## How it works

<p align="center">
  <img src="docs/img/RLB_workflow.png" alt="RepLibBuilder workflow — Step 1 evaluate/standardize and Step 2 build" width="900">
</p>

<p align="center">
  <sub>
    <b>The RepLibBuilder workflow with default curated Dfam input.</b>
    <b>Step 1 &middot; <code>evaluate</code></b> — public databases <b>(a)</b> and <i>de novo</i>
    libraries <b>(b)</b> are header-normalized <b>(c)</b> through a shared TE-label mapping
    dictionary. Repbase and curated Dfam entries pass straight through <b>(d)</b>, while <i>de novo</i>
    and retained uncurated Dfam primary entries undergo diagnosis using TEsorter
    classifications <b>(e)</b>. Both streams are merged <b>(f)</b> into a TE library.
    The interactive report summarizes the results <b>(g)</b>.
    <b>Step 2 &middot; <code>build</code></b> — the raw library is filtered by diagnostic tag,
    database &amp; class, and length <b>(h)</b>, then stratified-clustered within each of the
    eight TE classes <b>(i)</b> to produce the final library <b>(j)</b>. Headers record the source, ID and
    classification, with a diagnostic tag for records that underwent diagnosis <b>(k)</b>.
  </sub>
</p>

RepLibBuilder is driven by a single script with **one required subcommand**:

```bash
python RepLibBuilder.py evaluate  -o <out_dir> [inputs ...]      # Step 1
python RepLibBuilder.py build     -i <step1_combined_raw.fa> -o <out_dir> [options ...]   # Step 2
```

| Step | Subcommand | Purpose |
|------|------------|---------|
| 1 | `evaluate` | Extract → standardize → diagnose/score/repair → merge all inputs; emit statistics + an HTML report. |
| 2 | `build` | Filter the merged library by tag / DB+class / length, then perform stratified CD-HIT clustering to remove redundancy. |

Check the version at any time:

```bash
python RepLibBuilder.py --version      # -> RepLibBuilder v1.1.0
python RepLibBuilder.py evaluate --help
python RepLibBuilder.py build --help
```

---

## Installation

RepLibBuilder needs a Unix-like environment, Python ≥ 3.10, and two external tools
(**TEsorter** and **CD-HIT**). The provided conda environment installs everything, including
the external tools from bioconda.

```bash
# 1. Clone the repository
git clone https://github.com/Xiang-Yunpeng/RepLibBuilder.git
cd RepLibBuilder

# 2. Create and activate the conda environment (env name: RLB_env)
conda env create -f environment.yml
conda activate RLB_env

# 3. Verify
python RepLibBuilder.py --version
TEsorter --version
cd-hit -h | head -1
```

**Dependencies** (from `environment.yml`, channels `conda-forge` / `bioconda`):

| Package | Version | Role |
|---------|---------|------|
| python | ≥ 3.10 | runtime |
| biopython | ≥ 1.80 | FASTA/sequence handling |
| numpy | ≥ 2.3.3 | length statistics (N50, medians) |
| h5py | ≥ 3.14.0 | reading the Dfam `.h5` database |
| pyyaml | — | configuration parsing |
| tesorter | ≥ 1.5.1 | classification for diagnosis (including pass-2 similarity assignments) |
| cd-hit | ≥ 4.8.1 | clustering (`cd-hit-est`, `cd-hit-est-2d`) |

> **Note.** The Dfam `famdb` toolkit is **bundled** under `modules/famdb/` and is called
> internally — you do not need to install it separately.

---

## Quick start

```bash
# Step 1: evaluate + standardize + merge everything
python RepLibBuilder.py evaluate \
  --repbase Repbase.fa \
  --dfam_db path/to/dfam_famdb_dir --tax_id 7955 \
  --hite HiTE.fa --edta EDTA.fa --rm2 RM2.fa \
  -o ./workspace/step1 \
  -t 8 -db rexdb-metazoa

# Inspect ./workspace/step1/04.report/evaluation_report.html in a browser,
# then decide which tags/classes to drop.

# Step 2: filter by diagnosis, then cluster
python RepLibBuilder.py build \
  -i ./workspace/step1/03.merge_db/step1_combined_raw.fa \
  -o ./workspace/step2 \
  --filter_db "RM2:Unknown,EDTA:Unknown" \
  -c 0.8 -aL 0.8 -aS 0.8 \
  -t 16

# Final library: ./workspace/step2/02.cluster/step2_clustered_final.fa
```

---

## Step 1 — `evaluate`

> Extract, standardize, diagnose/score/repair, and merge all input libraries.

### Arguments

**Public database inputs**

| Flag | Argument | Default | Description |
|------|----------|---------|-------------|
| `--repbase` | `FILE` | – | Path to a **raw Repbase FASTA export** (GIRI format; see [Configuring the public databases](#configuring-the-public-databases)). |
| `--dfam_db` | `DIR` | – | Directory of unpacked FamDB files; format 2.0.0/3.0.0 and the compatible bundled reader are selected from HDF5 metadata. |
| `--tax_id` | `ID` | – | NCBI Taxonomy ID. **Required whenever `--dfam_db` is used.** |
| `--dfam_curation` | `MODE` | `curated` | Which Dfam families to extract: `curated` (DF families and auxiliary entries), `uncurated` (DR records), or `all`. |
| `--dfam_no_diag` | – | off | Pass included Dfam uncurated families through without diagnosis; requires `--dfam_curation uncurated` or `all`. By default, included uncurated families enter diagnosis. |
| `--dfam_keep_unknown` | – | off | Keep Unknown families and their buffers from **both curated and uncurated** Dfam; works with every curation mode. |
| `--dfam_keep_tmp` | – | off | Keep the intermediate EMBL export and the pre-filter FASTA in `01.public_db/Dfam/`. |

> Both `--dfam_no_diag` and `--dfam_keep_unknown` require `--dfam_db`.
> `--dfam_no_diag` additionally requires `--dfam_curation uncurated` or `all`.
> `--dfam_keep_unknown` works with `curated` (including the default), `uncurated`, or `all`.
> Invalid combinations are rejected before creating output directories.
>
> **Choosing `--dfam_curation`.** Dfam curates only part of its holdings; the rest are
> machine-generated `DR` families. For many lineages — most plant genomes among them — there
> are **no curated families at all**, so the default `curated` mode returns just a handful of
> root-level ancestral entries rather than an error. Check your taxon first with the bundled
> toolkit and use `all` when the uncurated pool is the substantive one:
>
> ```bash
> # Dfam 3.9 / FamDB 2.0.5 example: curated vs. all for Oryza sativa (4530)
> python modules/famdb/famdb.py -i /path/to/Dfam lineage -adc -f totals 4530   # -> 0 lineage-specific
> python modules/famdb/famdb.py -i /path/to/Dfam lineage -ad  -f totals 4530   # -> 1905 lineage-specific
> ```
>
> Step 1 also warns on its own whenever `curated` mode retains fewer than 100 families and
> reports the available uncurated count when it can be determined. The chosen mode and the resulting counts are recorded under
> `Public_DB_Provenance` in `04.report/merge_stats.json`.

**De novo prediction inputs**

| Flag | Argument | Default | Description |
|------|----------|---------|-------------|
| `--hite` | `FILE` | – | HiTE output FASTA. |
| `--edta` | `FILE` | – | EDTA output FASTA. |
| `--rm2` | `FILE` | – | RepeatModeler2 output FASTA. |

**Configuration**

| Flag | Argument | Default | Description |
|------|----------|---------|-------------|
| `-o`, `--out_dir` | `DIR` | **required** | Base output directory. |
| `-t`, `--threads` | `INT` | `4` | Threads for TEsorter. |
| `-db`, `--te_db` | `NAME` | `rexdb-metazoa` | HMM database for TEsorter. Choices: `gydb`, `rexdb`, `rexdb-plant`, `rexdb-metazoa`, `rexdb-v3`, `rexdb-plantv3`, `rexdb-metazoav3`, `rexdb-pnas`, `rexdb-line`, `sine`. |
| `-m`, `--mapping` | `FILE` | built-in | Custom TE mapping dictionary. Leave unset unless you maintain your own dictionary. |

At least one input (public **or** de novo) must be supplied; an empty input
selection is rejected before output directories are created. De novo libraries
are optional: Dfam with `--dfam_curation uncurated` or `all` can independently
produce diagnostic scores, repair tags, merged FASTA, and JSON/HTML reports.
The TEsorter `--threads` and `--te_db` settings also apply to this diagnosis.

Repbase-only, curated-only, and `--dfam_no_diag` runs without de novo inputs
produce the pooled library and source/count summary, without diagnostic scores.
If Unknown filtering leaves no uncurated primary families, TEsorter is skipped
and a zero-count diagnostic report is produced. The HTML report distinguishes
an empty diagnostic set from a run with no diagnosis.

### What it does

1. Validates Dfam settings and required partitions, then builds the numbered output tree (`01.public_db` … `04.report`).
2. Loads the shared TE dictionary.
3. **Repbase** (if given): cleans, normalizes, and de-duplicates.
4. **Dfam** (if given): extracts the lineage of `--tax_id` via the bundled `famdb` — curated
   families only unless `--dfam_curation` says otherwise — converts EMBL → FASTA, and drops
   Unknown-class families by default. `--dfam_keep_unknown` retains Unknown
   families and their buffers from both curated and uncurated Dfam. Retained uncurated primary
   families then use the same diagnosis/repair engine as de novo inputs by default;
   `--dfam_no_diag` restores the public pass-through path. Curated entries
   keep their existing handling. Dfam-only input is sufficient to run uncurated diagnosis.
5. **De novo** libraries (if any): normalize headers → run TEsorter → diagnose/score/repair
   each sequence (see [Diagnostic tags & scoring](#diagnostic-tags--scoring)).
6. Pools all standardized sequences into `03.merge_db/step1_combined_raw.fa`.
7. Generates `04.report/evaluation_report.html` and the backing JSON.

The pooled FASTA `step1_combined_raw.fa` is the input to Step 2.

---

## Step 2 — `build`

> Filter the merged library by diagnosis, then cluster to remove redundancy.

### Arguments

**Input / output**

| Flag | Argument | Default | Description |
|------|----------|---------|-------------|
| `-i`, `--input` | `FILE` | **required** | Merged raw FASTA from Step 1 (`step1_combined_raw.fa`). |
| `-o`, `--out_dir` | `DIR` | **required** | Base output directory for Step 2. |
| `-t`, `--threads` | `INT` | `8` | Threads for parallel CD-HIT clustering. |
| `-m`, `--mapping` | `FILE` | built-in | Custom TE mapping dictionary (default is built-in). |

**Filtering** (all optional; comma-separated lists)

| Flag | Grammar | Example | Description |
|------|---------|---------|-------------|
| `--filter_tag` | `Tag,Tag,...` | `Unverified,Exempted` | Drop sequences carrying any listed diagnostic tag. **Case-sensitive.** |
| `--filter_db` | `Software:Class,...` | `RM2:Unknown,EDTA:Unknown` | Drop specific classes from specific source tools. |
| `--filter_length` | `Software:Class:max|min:Value,...` | `EDTA:SINE:max:1000,RM2:DNA:min:50` | Drop sequences of a given tool+class outside a length bound (strict `>` / `<`). |

Filters are applied per record in a fixed order — **tag → DB+class → length** — and the first
match drops the sequence. Malformed items are silently ignored.

**CD-HIT clustering**

| Flag | Default | Description |
|------|---------|-------------|
| `-c` | `0.8` | Sequence-identity threshold. |
| `-aL` | `0.8` | Alignment coverage of the longer sequence. |
| `-aS` | `0.8` | Alignment coverage of the shorter sequence. |
| `--no_stratify` | off | Cluster all TE sequences in a **single** CD-HIT run instead of one run per class. Non-TE / structural sequences are held out in either mode; `-c/-aL/-aS` still apply. |
| `--dedup_unknown` | off | **Opt-in.** After clustering, drop fully-Unknown consensus that a classified consensus already covers (`cd-hit-est-2d`). |
| `--dedup_unknown_id` | `0.8` | Identity threshold for `--dedup_unknown`, applied to the shorter (Unknown) sequence. Must be within `[0.75, 1.0]`. |
| `--dedup_unknown_cov` | `0.8` | Coverage (`-aS`) on the Unknown sequence for `--dedup_unknown`. |
| `--dedup_unknown_aL` | `0.0` | Coverage (`-aL`) on the longer (classified) sequence. `0.0` = off; raise (e.g. `0.8`) for a stricter, more symmetric containment test that spares small Unknown fragments of large elements. |

> The three `--dedup_unknown_*` values are only validated/used when `--dedup_unknown` is set.

The CD-HIT word size `-n` is derived automatically from `-c` (e.g. `c=0.8 → n=5`), so you never
set it manually.

---

## Diagnostic tags & scoring

Step 1 assigns one of five tags to each diagnosed *de novo* record or uncurated Dfam
primary record and reports an aggregate **confidence index** for each diagnosed source. Use the tags to guide Step-2 filtering.

### The five tags

| Tag | Confidence | Meaning |
|-----|-----------|---------|
| 🟢 `Confirmed` | high | The tool's confident class matches TEsorter's class (superfamily reconciled where possible). |
| 🟢 `Corrected` | high | The tool's confident class **conflicts** with a confident TEsorter class → forced override to TEsorter's class/superfamily. |
| 🟢 `Recovered` | high | The tool labelled the sequence `Unknown`, but TEsorter assigned a known class → relabelled. |
| 🟢 `Exempted` | keep | No TEsorter classification row, length < 1000 bp, and a standardized SINE class or an input MITE label. |
| 🟡 `Unverified` | review / keep | The available classifications did not resolve the record, and no exemption applied. The source label is retained. |

> **There is no `Suspected_FP` tag.** Earlier development builds included a length-based
> "suspected false positive" review (the *> 4 kb with no domain* heuristic and an automatic DROP
> rule). It was **removed** after five-species benchmarking refuted the heuristic. Sequences that
> would have been flagged now simply fall through to `Unverified` and are retained — nothing is
> dropped or penalized automatically for length. Passing `--filter_tag Suspected_FP` in Step 2 is
> therefore a no-op.

> **Interpreting `Unverified`.** Short or non-autonomous elements may lack a
> TEsorter assignment. Review these entries before applying a tag filter.

### Confidence-index scoring

**Track A** applies when TEsorter returns a classification row. The assignment may
come from a domain hit or a pass-2 similarity match. When the classes agree,
their superfamily labels determine the score.

| Outcome | Score |
|---------|-------|
| Class agrees; superfamilies confident **and** compatible (exact match or Dfam parent–child) | **+3** Perfect |
| Class agrees; TEsorter superfamily is Unknown (cannot refute) | **+2** Asymmetric |
| Class agrees; superfamilies confident but incompatible, **or** source superfamily `Unknown` + known TEsorter superfamily at the same class | **+1** Fuzzy |
| Source class `Unknown`; TEsorter assigned a known class | **−1** Miss |
| Known source class differs from the standardized TEsorter class | **−2** Conflict |

**Track B** applies when TEsorter returns no classification row. The source label and length determine the score.

| Outcome | Score |
|---------|-------|
| Short SINE / MITE (< 1000 bp) | **+0.5** |
| Short truncated copy of a domain-bearing class (LTR/LINE/DNA/RC/PLE) | **0** |
| Everything else | **0** |

Per-tool aggregates reported: `Absolute_Score`, `Normalized_Score` (per 100 sequences),
`Mean_Scored`, `Scored_Count`, `Total_Count`, plus the detailed per-bucket breakdown.

### Diagnostic header format

Repaired sequences carry a structured header:

```
><software>_<tag>_<seq_id>#<Class/Superfamily>
# e.g.  >EDTA_Confirmed_rnd-1_family-12#DNA/hAT
#       >HiTE_Unverified_seq7#Unknown
```

---

## Stratified clustering & `--dedup_unknown`

Pooling all sequences into a single CD-HIT run frequently produces **chimeric consensus
sequences**, where loosely structured elements are merged with unrelated classes on the basis of
short, spurious alignments. RepLibBuilder avoids this by clustering **per TE class**.

**Clustered bins (8):** `DNA`, `LTR`, `SINE`, `LINE`, `RC`, `PLE`, `RETROPOSON`, `UNKNOWN`.
In the default stratified mode each becomes its own CD-HIT run; a LINE can never merge with a
DNA transposon. Under `--no_stratify` all eight collapse into a single `ALL` bin.

**Held out from clustering (in either mode):** non-TE / structural classes are passed through
unchanged — `Satellite`, `Simple_repeat`, `Low_complexity`, `snRNA`, `tRNA`, `rRNA`, `scRNA`,
`ncRNA`, and similar. (CD-HIT-EST's coverage model is ill-suited to tandem repeats, and functional
families such as tRNA isoacceptors can legitimately exceed 80% identity.)

Because the biological superclasses are isolated **before** clustering, the loose default
thresholds (`-c 0.8 -aL 0.8 -aS 0.8`, the "80/80/80 rule") can be applied safely — collapsing
divergent copies of the same family into one representative without risking inter-class chimeras.

**`--dedup_unknown` (optional).** After clustering, a single `cd-hit-est-2d` pass compares the
`UNKNOWN` consensus against the classified consensus and drops any Unknown sequence that a
classified consensus already contains (directional containment on the Unknown side). This raises
the classified share of the final library without touching the classified set. Dropped sequences
are logged to `02.cluster/dedup/dropped_unknown.tsv`. The step is non-fatal: if it fails, the full
clustered library is retained.

---

## Output layout

### Step 1 (`evaluate`)

```
<out_dir>/
├── 01.public_db/
│   ├── Repbase/
│   │   ├── Repbase_custom.fixed.unique.fa
│   │   ├── dropped_sequences.log
│   │   └── unmatched_labels.log
│   └── Dfam/
│       ├── Dfam_taxID_<tax_id>_clean.fa  # pass-through families and their buffers
│       ├── Dfam_uncurated.fa            # primary families only, when diagnosing
│       ├── Dfam_records.json            # accession, original curation/labels and repair provenance
│       ├── Dfam_diagnosed_buffers.fa    # buffers inherit parent tags
│       └── diagnosis/                  # Dfam_clean.fa, Dfam.cls.tsv, Dfam_repaired.fa
├── 02.denovo_db/
│   ├── HiTE/  (HiTE_clean.fa, HiTE.cls.tsv, HiTE_repaired.fa)
│   ├── EDTA/  (EDTA_clean.fa, EDTA.cls.tsv, EDTA_repaired.fa)
│   └── RM2/   (RM2_clean.fa,  RM2.cls.tsv,  RM2_repaired.fa)
├── 03.merge_db/
│   └── step1_combined_raw.fa          # <- input to Step 2
└── 04.report/
    ├── evaluation_report.json
    ├── merge_stats.json
    └── evaluation_report.html         # open in a browser
```

### Step 2 (`build`)

```
<out_dir>/
├── 01.filter/
│   └── step2_filtered.fa
└── 02.cluster/
    ├── step2_clustered_final.fa       # <- your final, non-redundant library
    └── dedup/                         # only when --dedup_unknown is set
        ├── unknown_kept.fa
        └── dropped_unknown.tsv
```

---

## The interactive HTML report

`04.report/evaluation_report.html` is a single HTML page (light/dark toggle) with:

- A **legend** for the confidence-index scoring and the five diagnostic tags.
- A **global pool summary** — total pooled sequences and a source-composition donut.
- A cross-source **tag distribution** (stacked bar of the five tags), including Dfam uncurated when diagnosed.
- Per-tool **quality profiling** — normalized / mean / absolute confidence scores, a
  Count / Median / N50 table for the major classes, and an eight-axis diagnostic radar.

Diagnostic counts and scores cover primary Dfam families only. Derived buffers are
counted separately in the source-composition plot and remain part of the pooled
sequence total. `merge_stats.json` retains `Public_DB` and `Denovo_DB`, and adds
`Diagnosed_DB.Dfam`, `Derived_DB.Dfam` and `Source_Totals` when Dfam diagnosis is used.
Dfam retains its source identity throughout; diagnosis does not make a DR entry curated.

> **Note.** The report loads its charting libraries (ECharts, Tailwind CSS) from a CDN, so an
> internet connection is required to render it. Copy the HTML to a machine with browser + network
> access if you generate it on an offline compute node.

---

## Input requirements

- **Repbase** (`--repbase`, optional) — the raw GIRI Repbase **FASTA export**. Not redistributed
  with this repository; you must obtain and configure it yourself (see
  [Configuring the public databases](#configuring-the-public-databases)).
- **Dfam** (`--dfam_db` + `--tax_id`, optional) — a Dfam **FamDB directory** (the folder of
  partition `.h5` files) plus your species' NCBI Taxonomy ID. Not redistributed; you configure it
  yourself (see [Configuring the public databases](#configuring-the-public-databases)).
- **De novo libraries** (optional) — the FASTA output of HiTE, EDTA, and/or RepeatModeler2 for your genome. Public-only runs are supported.
- **TEsorter** and **CD-HIT** must be on `PATH` (both are installed by `environment.yml`).

---

## Configuring the public databases

RepLibBuilder merges two public repeat databases — **Repbase** and **Dfam** — with your *de novo*
predictions. **Neither database is redistributed with this repository; you must obtain and
configure them yourself.** Both are optional (you may run with *de novo* libraries only), but when
you pass `--repbase` / `--dfam_db` they must be set up as described here.

### Repbase (`--repbase`)

- **What to provide.** The **raw Repbase FASTA export** — the classic GIRI format whose header
  lines carry three tab-separated fields (`Name`, `Classification`, `Species`), and whose
  classification field uses Repbase's own superfamily vocabulary (`Gypsy`, `Copia`, `hAT`,
  `Mariner/Tc1`, `EnSpm/CACTA`, `SINE2/tRNA`, …). RepLibBuilder cleans, normalizes, and
  de-duplicates it.
- **Input source.** Supply a Repbase export in the tab-delimited FASTA header
  format above. See the [GIRI Repbase site](https://www.girinst.org/repbase/)
  for the original database.
- **Note.** This raw FASTA is a *different product* from the EMBL-formatted **"Repbase RepeatMasker
  Edition"** that RepeatMasker itself consumes. RepLibBuilder's `--repbase` expects the **plain
  FASTA export**, not the RepeatMasker-Edition `.embl` files.

### Dfam (`--dfam_db` + `--tax_id`)

Provide a directory of unpacked FamDB `.h5` files and your species' NCBI
`--tax_id`. RepLibBuilder reads the HDF5 `famdb_version` metadata and selects
one of the two bundled readers automatically. No version flag is needed;
the directory name does not select the reader. `db_version` records the Dfam
release separately from the FamDB file format.

| Database tested | FamDB format | Bundled reader | Required data |
| --- | --- | --- | --- |
| Dfam 3.9 | 2.0.0 | `modules/famdb/` (2.0.5) | Root and lineage partitions |
| Dfam 4.0 | 3.0.0 | `modules/famdb_v3/` (3.0.0) | Root and selected consensus components |

Obtain the appropriate files from the versioned
[Dfam 3.9](https://www.dfam.org/releases/Dfam_3.9/families/FamDB/) or
[Dfam 4.0](https://www.dfam.org/releases/Dfam_4.0/families/FamDB/) directory.
Keep one export per directory, preserve its filenames, and unpack `.h5.gz`
files before passing the directory to RepLibBuilder. For Dfam 4.0, provide
`dfam40.0.h5` plus the relevant `curated.consensus` (`cc`) and/or
`uncurated.consensus` (`uc`) components. HMM (`ch`/`uh`) components are not
required for consensus extraction.

The existing `--dfam_curation curated|uncurated|all` parameter still selects
the exported family set; its default remains `curated`. Following FamDB, only
accessions matching `DR` plus nine digits are uncurated; auxiliary entries such
as tRNAs belong to the curated export and pass through without diagnosis.
If a valid taxon has no matching consensus families, an empty library/report
is produced after the HDF5 indexes confirm that the selection is empty.
Unexpected empty exports remain errors when matching families exist. For format 3.0.0,
`curated` requires only the applicable `cc` partitions, `uncurated` requires
`uc`, and `all` requires both. Root metadata is always required.
Unknown-class Dfam families are filtered by default. `--dfam_keep_unknown`
retains them in every curation mode, including the default `curated` mode.

Included uncurated families are diagnosed by default. Use
`--dfam_no_diag` to retain the previous public pass-through
behavior for those entries. Repbase and curated Dfam remain pass-through.

| Curation mode | Default | With `--dfam_no_diag` |
| --- | --- | --- |
| `curated` | Curated entries pass through | Invalid combination |
| `uncurated` | Retained uncurated families are diagnosed | Pass through |
| `all` | Curated pass through; retained uncurated are diagnosed | Both pass through |

Unknown-class Dfam families and their derived buffers are discarded **before**
diagnosis by default. Explicit `--dfam_keep_unknown` retains both curated and
uncurated Unknown families and their buffers. Curated families pass through;
uncurated primary families receive `Recovered`, `Unverified`, or another
applicable tag through the shared engine unless diagnosis is skipped.

The two controls are independent: with `--dfam_curation uncurated` or `all`,
`--dfam_keep_unknown --dfam_no_diag` retains all exported Unknown families
without diagnosis. Omitting both flags filters Unknown first and diagnoses the
remaining uncurated families. The Dfam provenance records `keep_unknown` and
`keep_unknown_scope: "all"` to preserve this policy; `--dfam_curation` still
determines which families are exported.

Only primary uncurated families are sent to TEsorter. Their buffers receive
unique IDs and inherit the parent's tag without contributing extra diagnostic
scores. During `build`, removing a diagnosed parent by tag, class or length also
removes its derived buffers; explicit buffer filters can still remove buffers
independently. `Dfam_records.json` preserves accession, name, original curation,
original and standardized labels, final labels, tags and parent relationships.
The scoring rules, TEsorter default pass-2 behavior and build thresholds are unchanged.

Before creating output directories, RepLibBuilder validates the root,
export identity, file naming, TaxID, and partitions needed by the target's
**ancestors and descendants**, matching `families -a -d`. Missing required
partitions, mixed exports and unsupported formats stop the run with an
error. A component file ending in `.0.h5` is not mistaken for the root:
the HDF5 `root` attribute identifies it. Only the two file formats listed
above are currently accepted; older monolithic files are not supported.

The extraction command remains `families -f embl` with `-a -d` and the
selected curation flag. FamDB 3.0.0 also offers `check --component cc`
and `check --component uc`, but its exit code alone does not prove
completeness, and `check` does not cover descendants. RepLibBuilder uses
the root's partition metadata instead, and rejects upstream extraction
errors even when FamDB returns exit code zero.

The console and `04.report/merge_stats.json` Dfam provenance record the
database path, release, file format, selected reader, TaxID, curation and
required partitions. A low curated count may still be biologically expected:
use `--dfam_curation all` when you intend to include uncurated families.

---

## Repository layout

```
RepLibBuilder.py            # main CLI (evaluate / build)
environment.yml             # conda environment (RLB_env)
modules/
├── rating_module/          # Step-1 evaluation, scoring, repair, HTML report
├── build/                  # Step-2 filtering & stratified clustering
├── famdb/                  # bundled FamDB 2.0.5 for format 2.0.0 (CC0)
└── famdb_v3/               # bundled FamDB 3.0.0 for format 3.0.0 (CC0)
utils/                      # shared helpers
tests/                      # synthetic software regression tests
test/                       # analysis scripts from the v1.0.2 manuscript
```

---

## Citation

Cite [RepLibBuilder on Zenodo](https://doi.org/10.5281/zenodo.21473020)
and specify the software version used. The [v1.0.2 archive](https://doi.org/10.5281/zenodo.22038152)
remains available for reproducing earlier work.

The accompanying manuscript is in preparation; this section will be updated with the paper citation upon publication.

---

## License

RepLibBuilder is released under the **MIT License** — see [`LICENSE`](LICENSE).

The bundled `modules/famdb/` and `modules/famdb_v3/` toolkits are third-party
components from the Dfam Consortium, released under **CC0 1.0** (public domain).
See [`modules/famdb/NOTICE`](modules/famdb/NOTICE) and
[`modules/famdb_v3/NOTICE`](modules/famdb_v3/NOTICE).

---

*Maintained by Yunpeng Xiang. Bug reports and feature requests: please open a GitHub issue.*
