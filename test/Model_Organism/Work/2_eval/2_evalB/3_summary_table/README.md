# 3_summary_table — Dimension B base-level annotation accuracy three-line table (for the manuscript)

**Purpose**: evalB (BM_EDTA benchmark) labels every position of the genome base by base as
TP/FP/FN/TN, yielding Sensitivity/Precision/F1. This step consolidates these **library-level
base-level accuracy metrics** into **a single journal-style three-line table** (Table S3), ready to
be inserted directly into `RLB_manuscript.docx` (Mobile DNA, Word). The styling is identical to
Table S1 of Dimension D.

## Outputs

| File | Description |
|---|---|
| `make_table_dimB.py` | Generator script (programmatic, nothing transcribed by hand). By default `--evalb ..` reads the parent 2_evalB. |
| `verify_dimB.py` | Independent verification script; re-derives every cell from the source TSVs. Delivery requires a PASS. |
| `TableS_dimB_baselevel_annotation.csv` | Machine-readable master; TP/FP/FN/TN plus the three rates are **copied verbatim from the source TSV**, with additional `*_Mb_derived` derived columns. |
| `TableS_dimB_baselevel_annotation.docx` | Word three-line table (only the top / header / bottom rules; no vertical rules, no internal horizontal rules), ready to drop into the manuscript. |
| `TableS_dimB_baselevel_annotation_preview.pdf` | LibreOffice rendering of the docx (for checking layout only). |

## Table structure (locked)

- **5 species × 7 libraries = 35 data rows**, species in descending order of genome coverage
  (Z.mays→D.rerio→O.sativa→D.mel→A.thal, matching Dimension D).
- **7 libraries** (**no Public**): `HiTE · EDTA · RM2 · RLB-full · RLB-rep · RLB-clu · RLB-raw`.
  The genome masking produced by the Public curated library **is the ground truth against which
  TP/FP/FN/TN are called**; it is not itself scored and therefore gets no row.
  The last four are the RLB 2×2 ablation: full=+repair+cluster; rep=repair only; clu=cluster only; raw=naive merge.
- **Landscape page**, Times New Roman 9 pt; `COLW_IN` sums to 9.4".
- **Species names abbreviated and repeated on every row** (`Z. mays`/…, italics, not merged
  vertically), so every row still carries its species label across page breaks;
  the header row is set to repeat across pages. The CSV uses **full names** for machine reading.
- 7 metric columns: `TP (Mb) · FP (Mb) · FN (Mb) · TN (Mb) · Sensitivity · Precision · F1`.
  TP/FP/FN/TN are base counts in the source (large bp integers) and are shown in Mb via
  `round(bp/1e6, 1)` (derived, display only);
  **Sensitivity is the headline metric** and, like the other two rates, is kept verbatim to 4 decimals.

## Data source

- `../1_data/<species>/evalB_baselevel_summary.tsv`
  (key column `library`; columns: library, TP, FP, FN, TN, Sensitivity, Precision, F1)

## Re-running

```bash
python make_table_dimB.py --evalb .. --outdir .
python verify_dimB.py .. .
```
> The local WSL mount is read-only SSHFS; the masters were originally generated in a local venv
> (python-docx), verified cell by cell, and then scp'd here.

## Verification (passed)

`verify_dimB.py` re-derives every cell independently from the source TSVs, confirming that:
1. every CSV cell == the source TSV: TP/FP/FN/TN plus the three rates verbatim (species = full
   name), and `*_Mb_derived` matches the independent recomputation;
2. the docx is 36×9, every rendered cell == the source (TP/FP/FN/TN converted to Mb, rates verbatim,
   species = abbreviation on every row), and the **borders are exactly three rules** (header top
   1.0 pt + bottom 0.5 pt, last row bottom 1.0 pt, no rules elsewhere);
3. cross-check anchor: rice RLB-full TP=173751217/FP=51388507/FN=2880392, Sens=0.9837/Prec=0.7717,
   in agreement with "rice RLB .984" in MAIN_RESULTS (Sens≈TP/(TP+FN)).
Everything reports `[PASS]`, and the LibreOffice-rendered PDF was inspected by eye for layout
(header repeats across pages, bottom rule on the last row, the special characters ×/÷/·/−/⁶ in the
footnotes render correctly).

## Notes

- The low Precision of the broad-recall libraries (RLB/EDTA) follows from their recall-oriented
  design and is not a quality defect (see Results); Sensitivity is the headline for this dimension.
- The docx styling machinery (`_set_border` etc.) is carried over verbatim from Dimension D's
  `make_table_dimD.py`; only `load/METRICS/LIBS/COLW_IN/caption/footnotes/table_number` were changed.
