# 4_summary_table — Dimension D combined three-line table (for the manuscript)

**Purpose**: evalD yields many metrics, but the main figure can only show 4 dimensions (coverage /
redundancy / Unknown / library size); the rest (Cov_efficiency, Unknown by bp, sequence counts, etc.)
have nowhere to go. This step consolidates **all library-level efficiency metrics** from evalD into
**a single journal-style three-line table**, ready to be inserted directly into `RLB_manuscript.docx`.

## Outputs

| File | Description |
|---|---|
| `make_table_dimD.py` | Generator script (programmatic, nothing transcribed by hand). By default `--evald ..` reads the parent evalD. |
| `TableS_dimD_library_efficiency.csv` | Machine-readable master; **every cell is copied verbatim from the source TSV** (no recomputation, no rounding). |
| `TableS_dimD_library_efficiency.docx` | Word three-line table (only the top / header / bottom rules; no vertical rules, no internal horizontal rules), ready to drop into the manuscript. |
| `TableS_dimD_library_efficiency_preview.pdf` | LibreOffice rendering of the docx (for checking layout only). |

## Table structure (locked)

- **5 species × 8 libraries = 40 data rows**, species in descending order of genome coverage
  (Z.mays→D.rerio→O.sativa→D.mel→A.thal, matching the small-multiples figure).
- **Landscape page**: the 9 columns are fairly wide, and only landscape fits them without
  hyphenating the header; Times New Roman 9 pt.
- **Species names abbreviated and repeated on every row** (`Z. mays`/`D. rerio`/…, matching the
  figure), **not merged vertically** — this way every one of the 40 rows still carries its species
  label across page breaks, so no continuation page starts blank (the header row is also set to
  repeat across pages). The CSV uses **full names** (`Zea mays` etc.) for machine reading/sorting.
- Library order (8): `Public(curated) · HiTE · EDTA · RM2 · RLB-full · RLB-rep · RLB-clu · RLB-raw`.
  The last four are the RLB 2×2 ablation: full=+repair+cluster; rep=repair only; clu=cluster only; raw=naive merge.
- 7 metric columns: Sequences (n) · Library size (Mb) · Genome coverage (%) ·
  Cov. efficiency (%/Mb) · Unknown by count (%) · Unknown by bp (%) · Redundancy (%).
- **Redundancy is taken only at the headline threshold c=0.80, aS=aL=0.80** (the same convention as
  the main figure); Public has no consensus redundancy → “—” in the table / `NA` in the CSV.
  The 0.90 and 0.95 levels are held over for Table S6 (redundancy sensitivity).
  (This table = **Table S1**; the SI tables are numbered in manuscript order D→A→B→E→C = S1→S5,
  i.e. D=S1 / A=S2 / B=S3 / E=S4 / C=S5; S6 is reserved for the redundancy-sensitivity table.)

## Data source

- `../1_inform/<species>.inform.tsv` → Seq_count / Total_Mb / Unknown_pct /
  Unknown_bp_pct / Genome_cov_pct / Cov_efficiency
- `../2_redun/<species>/redun_summary.tsv` → Redundancy_pct (filtering the c=0.80 & aS=aL=0.80 row)

## Re-running

```bash
python make_table_dimD.py --evald .. --outdir .
```
> The local WSL mount is read-only SSHFS, so the script runs on the server in `repeat` or any
> environment that has python-docx; the masters were originally generated in a local venv and
> verified cell by cell before being scp'd here (see below).

## Verification (passed)

`verify_table.py` re-derives every value independently from the source TSVs, confirming that:
1. every CSV cell == the source TSV verbatim (species = full name);
2. the docx is 41×9, every rendered cell == the source (species = abbreviation, one per row), and
   the **borders are exactly three rules** (header top 1.0 pt + bottom 0.5 pt, last row bottom
   1.0 pt, no other horizontal or vertical rules).
All 40 rows × 7 columns report `[PASS]`; the LibreOffice-rendered PDF was also inspected page by page
(header repeats across pages, bottom rule on the last row, the special characters —/÷/×/− in the
footnotes all render correctly).

## Notes

- `Cov_efficiency = Genome_cov_pct(%) ÷ Total_Mb` structurally favours small libraries, so the main
  small-multiples figure deliberately does not plot it and uses two independent axes — coverage and
  library size — instead; this table nonetheless reports it faithfully alongside the other metrics.
- The docx master is produced by python-docx in Times New Roman 9 pt.
