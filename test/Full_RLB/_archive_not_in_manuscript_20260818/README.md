# _archive_not_in_manuscript_20260818 — everything in Full_RLB that did not make it into the manuscript

Created 2026-08-18. **Nothing here has been deleted; it was only `mv`'d over from its original location.**
The item-by-item ledger is in `archive_manifest.tsv` in this directory (original relative path / size / category),
and `restore.sh` puts everything back in one go (moved back exactly as listed, never overwriting an existing name).

This directory **mirrors the original relative paths exactly**; for example
`_archive_not_in_manuscript_20260818/3_plot/1_figure/Fig_zebrafish_brief.pdf`
originally lived at `3_plot/1_figure/Fig_zebrafish_brief.pdf`.

---

## 0. Why archive at all

The manuscript ends up using only three figures, all of which stay where they were:

| | Path |
|---|---|
| Main figure (standardization) | `1_Sankey_diagram/3_figure/Fig_sankey_ALL.pdf` |
| Main figure (health check) | `3_plot/1_figure/Fig_zebrafish_combined.pdf` |
| Companion figure | `6_plot_LINE/1_figure/Fig_LINE_truncation.pdf` |

The supplement additionally carries five single-species Sankey diagrams `1_Sankey_diagram/3_figure/Fig_sankey_<species>.pdf`, also still in place.
Apart from these figures, the scripts that generate them, the data they read, and the criteria and documentation,
the five categories below go into neither the main text nor the supplement and were moved here.

---

## 1. Analysis lines that did not enter the manuscript

### `7_containment_LINE/` (5.9 MB)

A library-to-library containment test: taking the LINE entries of EDTA / RM2 and blasting them against the HiTE library, asking "are the fragments substrings of HiTE elements?"

- Zero consumers anywhere in the code base: the plotting scripts of the two final figures, the draft Results section
  and the caption document never reference it.
- Its input is word-for-word the same as that of `5_check_LINE/` (each species' `step1_combined_raw.fa`),
  and the query-set entry counts agree value for value (zebrafish EDTA 265 / RM2 271); it is a **sister analysis under the same convention, not an obsolete earlier version**.
- ★ A whole section, §4.3 of `LOGIC_LINE_and_SINE_diagnostics.md`, is built on it, and points to it as the source of the numbers in four places.
  **When citing the numbers of §4.3, come here for the raw table** (`7_containment_LINE/6_summary/containment_by_species.tsv`).
- ★ Lines 346–349 of that same document originally carried a proposal: turn it into panel (E) of the companion figure to plug the methodological gap
  left by the Repbase self-hit in panel (C). **On 2026-08-18 the user ruled that proposal void, and the companion figure was fixed at four panels.**
  If a reviewer later presses on the circularity of panel (C), this line is ready-made supplementary material; `restore.sh 7_containment_LINE` moves the whole thing back.

---

## 2. Figures whose convention is obsolete

### `4_SINE_multispecies/2_figure/` (376 KB)

The SI figure of cross-species SINE accuracy, `FigS_SINE_across_species.{pdf,png}`, and its data `d1/d2/d3_*.tsv`.

- **Frozen on the old five-bucket convention of 2026-08-14**, in direct conflict with panel (G) of the main figure:
  zebrafish HiTE 26 entries / 83.9% (old) vs 24 entries / 77.4% (current), RM2 3 entries / 6.2% (old) vs 2 entries / 4.2% (current),
  Dfam 15→14 / 93.3% (old) vs 13 / 86.7% (current) — all three cells changed.
- Panel (G) of the main figure was switched on 08-18 to read `3_plot/0_data/p10_buckets6_sine.tsv`, which fully supersedes what this figure did.
- ★ **The README and `plot_fig.py` of this directory are the only place in the whole code base that records these two criteria**, so they were taken along as a block when archiving:
  1. the 600 bp SINE prior line must not be drawn across species — the longest SINE in the Arabidopsis gold standard is 1423 bp (that counter-example appears nowhere else);
  2. the cross-species reference band uses P10–P90, not the parent figure's min–max of 164–590.
  **If the main text or the Methods writes 600 bp as a general SINE prior, look at this counter-example first.**
- ★ `plot_fig.py` picks up its style through the relative path `../../3_plot/1_figure`, and the directory level has changed now that it has been moved here,
  so re-running it requires fixing `sys.path` first.

---

## 3. Alternative renderings and split-out figure versions (about 0.7 MB)

All of these were deliberately produced in parallel by the same scripts for comparison; **not one of them enters the main text.**

| Archived item | What it is |
|---|---|
| `3_plot/1_figure/plot_panel_E_alt_scatter.py` + `panel_E_alt_scatter.{pdf,png}` | the **2-D scatter / four-quadrant** alternative of panel (E) of the main figure |
| `3_plot/1_figure/plot_panel_E_alt.py` + `panel_E_alt_stacked.{pdf,png}` | the single-panel stacked-bar version of panel (E) of the main figure |
| `6_plot_LINE/1_figure/plot_panel_B_alt_scatter.py` + `panel_B_alt_scatter.{pdf,png}` | the scatter alternative of panel (B) of the companion figure |
| `6_plot_LINE/1_figure/plot_panel_B_alt.py` + `panel_B_alt_stacked.{pdf,png}` | the stacked-bar prototype of panel (B) of the companion figure (08-18 00:18; the official version is 16:08) |
| `3_plot/1_figure/Fig_zebrafish_brief.{pdf,png}` | a subset of the combined figure, panels A–C |
| `3_plot/1_figure/Fig_zebrafish_SINE.{pdf,png}` | a subset of the combined figure, panels D–G (panel letters renumbered A–D) |
| `3_plot/1_figure/_crop/` | 7 visual crops cut panel by panel out of the combined figure; one run of `crop_panels.py` regenerates them |

### Three side notes you have to know

1. ★ **This batch of scatter versions is the only executable source of that set of old numbers in the manuscript revision table
   (SINE over-long 50.0% / 79.2%, LINE 1.1% / 0.0%).** Those are on the **four-quadrant convention** and are not equivalent to the
   current **six-bucket convention** (57.5% / 89.6%, 7.9% / 6.3%); never mix them — this is exactly what pitfall 3 in section 5 of the working-progress notes (not distributed here) is about.
2. ★ **These scripts use relative imports** (`from plot_style import ...`, where `plot_style.py` is itself a symlink
   pointing into `3_plot/1_figure/`), so once moved out of `1_figure/` they **cannot be re-run directly**.
   Reproducing them requires `restore.sh` to move them back into place first.
3. ★ The colour scheme of these products is out of date: on 08-18 at 16:07 `E_truncated` was changed from light blue `#7EB7C9` to a soft purple `#B279A2`
   (raising the CIEDE2000 distance to the source colour of RM2, `#76B7B2`, from 10.12 to 38.28),
   whereas the mtimes of `panel_E_alt_*` are 00:20 / 11:34, **earlier than the colour change**.
   On top of that, `plot_panel_E_alt_scatter.py:43` hard-codes `#7EB7C9` as the background colour of the "too short" quadrant,
   and that colour change was never propagated, so re-running as-is produces purple points on a light-blue background — one colour with two meanings. Fix it before use.
4. `3_plot/1_figure/check_panelG_render.py` is used by passing it a `Fig_zebrafish_SINE.png` on the command line.
   That file is now archived, so before re-running this self-check, run `plot_figures.py` once
   (a single command emits the combined / brief / SINE versions together) and the products will regenerate automatically.

---

## 4. Intermediate products with zero consumers (about 330 MB)

### `2_check_SINE/1_blastn/gold_vs_SINE.m6` (3.1 MB)

The **reverse** blastn result of the SINE line.

- **Byte-for-byte identical** to `4_SINE_multispecies/3_Zebrafish/1_blastn/gold_vs_SINE.m6`
  (md5 `dd2c725a66fded0dfc5e90973cac7d90`), and that copy sits in a position that does have a downstream consumer
  (`3_gold_side/gold_side.tsv`), so it **stays where it is**.
- In the six-bucket classification, `max_gold_cov` and `E_truncated` are computed entirely from the subject coordinates of the **forward** m6
  (`classify_sine.py:29`); this file takes no part in it.
- `run_blastn.sh` and `1_blastn/db/` both stay in place, so it can be recomputed at any time.
- ★ The directory tree at `2_check_SINE/README.md:353` is therefore now out of step with reality.

### `1_RLB/step2/step2_result/01.filter/` and `02.cluster/dedup/` for the five species (about 327 MB)

- `01.filter/step2_filtered.fa` (180 MB over the five species): the Filtering Summary of all five species' `step2.log`
  reads `Filtered by Tag/DB/Class/Length = 0` and `Passed = Total` throughout, i.e. **this step filtered out nothing at all**.
  For fruit fly, measured after stripping line breaks, the md5 is the same on both sides, `7d55db5fd2547db6494be6401f9eb80b`,
  so it is a copy of `step1_combined_raw.fa`, which is still in place (across 2599 headers the only difference is
  trailing whitespace on 9 Dfam ARTEFACT lines).
- `classified.fa` / `unknown.fa` / `unknown_kept.fa` / `unknown_kept.fa.clstr` under `02.cluster/dedup/`
  (about 148 MB in total): intermediate states of redundancy removal, with every summary number already written into `step2.log`.
- **All three genuine downstream consumers read only `02.cluster/step2_clustered_final.fa`**:
  `1_Sankey_diagram/.../build_trace.py:140`, `0_check/check_result.sh:10`,
  `3_plot/0_data/make_data.py:42`. That file and the `02.cluster/` directory itself **both stay in place**.
- ★ `dedup/dropped_unknown.tsv` (280 KB over the five species) is the only entry-level audit trail of `--dedup_unknown`,
  and **at the user's request it stays in place and was not archived**.

---

## 5. Caches and empty directories (about 0.23 MB)

9 `__pycache__` / `__pycache__.old_20260818` directories, plus 7 empty directories
(`4_SINE_multispecies/{4_Corn,5_Fruitfly}/{2_classify,3_verify}` are the empty shells left by the species where the guard aborted;
`{Rice,Corn,Zebrafish}/2_mask/` are placeholders left because RepeatMasker masking was never run).
They were moved here under the "move, never delete" rule; delete them yourself if you want them gone.

---

## 6. ★ Things that were examined but **not** archived (do not touch them next time either)

This section matters more than the five above. Every item below was at some point judged "unused", and adversarial verification **overturned that judgement**:

| Not archived | Why it must not be touched |
|---|---|
| `3_plot/0_data/p3_class_composition.tsv`, `p6_base_fate.tsv`, `p7_buckets.tsv` | Not one of the seven panels reads them, but the `load()` at `plot_panels.py:60-63` **hard-codes the filenames in a list** and opens them unconditionally, while `read_tsv()` at `plot_style.py:158` is a bare `open()` with neither `try/except` nor an existence check — **move them away and the main figure throws FileNotFoundError before it draws the first panel**. All three together come to just 2.2 KB. |
| `3_plot/0_data/p9_scatter2d_sine.tsv` | The raw material for the independent re-check of panel (E)'s counts; item 1 of `check_panelE_data.py` is to count the six buckets out of it entry by entry, and the result must equal p10. |
| `3_plot/1_figure/check_panelE_regression.py` | It is an **assertion-style** gate (returns 0/1), whereas `check_pixel_regression.py` is **report-style** (exit code always 0, it only prints the number of differences); the two are not old and new versions of each other. Moreover README §7 leaves the decision about it hanging for the user (relax the criterion / keep it as the previous round's snapshot), and archiving it would be making that call on the user's behalf. |
| `4_SINE_multispecies/<five species>/3_gold_side/` and `0_bin/gold_side_table_sine.py` | It is the only reader of the SINE line's reverse m6 anywhere in the code base; the `SHORT_GOLD_LEN=150` in the script docstring and the switch to "probing with the LINE median length whether gold is copy-level" are criteria re-derived specifically for SINE (including the measured calibration of Arabidopsis 269/522, rice 44/239, zebrafish 0/18). In the table, zebrafish gives `cov_best ≈ cov_union ≈ 1.000` for all five sources, which is the **only direct evidence** by which the manuscript rules out the alternative explanation that "a true SINE was split into several fragments". Only about 160 KB in total. |
| `4_SINE_multispecies/6_summary/hite_by_module.tsv` and `hite_module_test.*` | The finding on the SINE side, that "the mislabelling comes from HiTE's TIR module", **is scientifically sound and has not been overturned** — HiTE's raw library literally contains `>TIR_311#SINE/tRNA`, the label is HiTE's own and RLB did not change it (100% of these entries carry the diagnostic tag Exempted). What was corrected is the **LINE side** (`5_check_LINE`); do not conflate the two. |
| `5_check_LINE/6_summary/hite_by_module.tsv` | "The whole table is void" does not hold: 12 of its 74 rows are genuine module-aggregate rows (largest n = 244). Among them the zebrafish TIR row (n=13) is the direct evidence for the load-bearing sentence of the `_LOGIC_` document, "splitting those 19 Corrected entries by their original HiTE module: TIR 13". The correct verdict is "diagnosed but not yet repaired", not "void". |
| `4_SINE_multispecies/6_summary/buckets_by_species.tsv` | Although it is a byte-level derivative of the per-species `buckets.tsv` (md5 `f609a12ff3ecb45363086fa73b283213`), it and `summary_by_species.tsv` (which is genuinely read by `_make_table_buckets6.py:118,151`) are sibling products of one and the same `summarize.py` call; splitting them apart would leave the reproduction checklist pointing at a missing file, and a re-run regenerates it in place anyway. |
| `2_check_SINE/1_blastn/db/` and the blastn databases of each species under `4_`/`5_` | They are what makes "recompute at any time" possible for the m6 files above. |
| The `run.log` / `step2.log` / `nohup.out` files throughout | Every summary number for `01.filter` and `dedup` exists only inside these logs. |

### And two structural traps

1. ★ **`6_plot_LINE/1_figure/plot_style.py` and `check_fig.py` are relative symlinks pointing into `3_plot/1_figure/`**,
   so the two figures share one style module and one plotting self-check. **`3_plot/` must not be moved or renamed as a whole**, or the companion figure's reproduction chain breaks on the spot.
2. ★ §7/§8 of `3_plot/README.md` states that this round left a batch of `*.bak_20260818` single-file snapshots and a `README.md.bak_20260818`;
   a `find` across the whole directory returns nothing — **those snapshots have already been cleaned up, and that part of the README is now false**.
   Which means the `panel_E_alt_*` products are the only surviving image record of the previous version of panel (E), and that is why this directory keeps them.

---

## 7. What happened after this archive was created (evening of 2026-08-18)

After this directory was set up, panel (E) of the main figure and panel (B) of the companion figure went through another revision: **only the within-segment counts were kept**,
while the whole-panel totals after each legend key, the `n = NN` on the upper right of each row, and the per-segment count strings on the lower right of each row were all deleted;
the strip of whitespace on the right was pulled back accordingly (`E_XMAX` 1.29 → 1.0, `SB_XMAX` 1.33 → 1.0) and the bars now fill the axes frame.
This has three consequences for this directory:

1. **`3_plot/1_figure/Fig_zebrafish_brief.*` and `Fig_zebrafish_SINE.*` have been replaced by the products of the revision.**
   The plotting script `plot_figures.py` emits three versions in one command, so after a re-run these two reappear in `3_plot/1_figure/`,
   and they have been moved back here again. **Every time the main figure is re-run in future, these two have to be moved back once more**, or the plotting directory drifts out of order again.

2. **The four alternative-rendering scripts were checked and are unaffected**: `plot_panel_E_alt.py`, `plot_panel_E_alt_scatter.py`,
   `plot_panel_B_alt.py` and `plot_panel_B_alt_scatter.py` reference none of the constants deleted this round
   (`E_ROW_FS` / `E_CELL_FS` / `SB_N_FS` / `SB_CELL_FS` / `SB_ROW_DY_N` / `SB_ROW_DY_CELL` /
   `SB_ROW_X` / `CELL_SEP` / `E_XMAX` / `SB_XMAX`), and they still run once `restore.sh` puts them back.
   But be clear about it: **what they draw is the pre-revision look** (with the whitespace, in the old colours), not the two figures now in the main text.

3. The note at the end of section 6 that "§7/§8 of `3_plot/README.md` about `*.bak_20260818` is now false" **has been fixed**:
   the READMEs of both plotting directories were brought into sync this round, and the four new `.bak_20260818` figure backups made during the revision
   were deleted at the user's request once verification passed. There is now no `.bak` anywhere in the directory.

★ One more thing to note: the four segments of companion-figure panel (B) that are narrower than 0.4 mm **no longer carry any count on the figure at all**
(the second line on the right of the row used to be the only carrier). Per-cell counts now live only in the top-level `table_six_bucket_counts_20260818.{md,tsv}`.
