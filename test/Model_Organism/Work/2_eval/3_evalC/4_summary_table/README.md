# 4_summary_table — Dimension C classification correctness three-line table (for the manuscript)

**Purpose**: evalC yields a large number of classification-correctness metrics, and the main figure
can only show the core few; the rest (Judged, the Misclass./Unclass. split, Superfamily concordance,
Novel, etc.) have nowhere to go. This step consolidates **all classification-correctness metrics**
from evalC into **a single journal-style three-line table** (Table S5), ready to be inserted directly
into `RLB_manuscript.docx`.

## Outputs

| File | Description |
|---|---|
| `make_table_dimC.py` | Generator script (programmatic, nothing transcribed by hand). Default `--src ../3_plotting/evalC_cross_species_tier80.tsv`. |
| `verify_dimC.py` | Independent read-back verification script (re-derives every value from the source TSV). |
| `TableS_dimC_classification_tier80.csv` | Machine-readable master; **every cell is copied verbatim from the source TSV** (no recomputation, no rounding), and it **includes the tier and composite score columns that the docx does not show**. |
| `TableS_dimC_classification_tier80.docx` | Word three-line table (only the top / header / bottom rules; no vertical rules, no internal horizontal rules), ready to drop into the manuscript. |
| `TableS_dimC_classification_tier80_preview.pdf` | LibreOffice rendering of the docx (for checking layout only). |

## Table structure (locked)

- **5 species × 7 libraries = 35 data rows**, species in descending order of genome coverage
  (Z.mays→D.rerio→O.sativa→D.mel→A.thal, matching the small-multiples figure and the Dimension D table).
- **Landscape page**: the 9 columns are fairly wide, and only landscape fits them without hyphenating
  the header; Times New Roman 9 pt.
- **Species names abbreviated and repeated on every row** (`Z. mays`/`D. rerio`/…), **not merged
  vertically** — when the 35 rows break across pages every row still carries its own species label
  (the header row is also set to repeat across pages). The CSV uses **full names** for machine
  reading/sorting.
- **7 libraries, no Public**: `HiTE · EDTA · RM2 · RLB-full · RLB-rep · RLB-clu · RLB-raw`.
  The last four are the RLB 2×2 ablation: full=+repair+cluster; rep=repair only; clu=cluster only; raw=naive merge.
  **Public (curated gold) is the reference standard for classification and is not itself scored as a
  library under evaluation** (hence it is absent from the table).
- 7 metric columns: **Matched (n) (headline)** · Judged (n) · Class. accuracy (%) ·
  Misclass. (%) · Unclass. (%) · Superfamily conc. (%) · Novel (n).
  Matched/Judged/Novel are integers (thousands separator); the four percentages are shown to 2
  decimals in the docx.
- The CSV additionally keeps every column of the source file (including `tier`=80 and the composite
  `score`), in the source column order.

## Data source

- A single cross-species file `../3_plotting/evalC_cross_species_tier80.tsv`
  (columns: species, tool, tier, matched, judge, class_acc, misclass, unclass,
  sf_conc, score, novel; all tier=80, i.e. the headline T*=0.80).
- Values are looked up by (species token, tool key).

## Re-running

```bash
python make_table_dimC.py --src ../3_plotting/evalC_cross_species_tier80.tsv --outdir .
```
> The local WSL mount is read-only SSHFS, so the script runs in an environment that has python-docx;
> the masters were originally generated in a local venv, verified cell by cell, and then scp'd here
> (without overwriting any existing file).

## Verification (passed)

`verify_dimC.py` re-derives every value independently from the source TSV, confirming that:
1. every CSV cell == the source TSV verbatim (species = full name; all 9 source metric columns
   including tier+score are verbatim);
2. the docx is 36×9, every rendered cell == the source (species = abbreviation, one per row;
   integers with thousands separators, percentages to 2 decimals), and the **borders are exactly
   three rules** (header top 1.0 pt + bottom 0.5 pt, last row bottom 1.0 pt, no other horizontal or
   vertical rules).

**Anchor check**: Oryza sativa / RLB-full(repair_cluster) → matched=2069,
class_acc=76.95 (source 76.94538…, to 2 decimals), novel=10835, consistent with "rice RLB
matched 2069, class_acc 76.9, novel 10835" in MAIN_RESULTS.

## Notes

- Judged ≤ Matched: only matched families that carry a class label enter the classification scoring.
- The composite `score` lives only in the CSV and does not go into the docx (the main text does not
  use it, and it would overload the table).
- The docx master is produced by python-docx in Times New Roman 9 pt.
