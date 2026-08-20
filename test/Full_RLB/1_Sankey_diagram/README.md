# Namespace-convergence Sankey diagram (manuscript main figure)

`.../Full_RLB/1_Sankey_diagram/`

What it shows: the five sources each label TEs in their own way, and RLB converges them onto a single set
of Dfam-canonical labels. The data come from the five-species RLB rerun in `Full_RLB/`
(see the parent directory's README — **read that first**).

**Status: all six figures were redrawn and finalized on 2026-08-14 (in-figure footnote removed + a single
scale shared by both ends + zebrafish switched to `6 18`). Do not regenerate them.**
Only the SI booktabs table is still outstanding; a draft figure caption is in section 6 of
the Sankey verification report kept with the manuscript on the author's machine.

> **Key points of the 2026-08-14 redraw** (full record in section 5 of the verification report above)
> - **No more in-figure footnote**: species name, n, 629/503/109 and the convention note were all removed; the manuscript caption and main text now carry them
> - **Both ends now share one scale** (the old version fixed the right end at 37.5% width), and the right column is vertically centred; a given ribbon has the same width at both ends
> - Final dimensions: PDF 416.16 x 574.849 pt = 5.780 x 7.984 inch; PNG 1734 x 2394 @ 300 dpi (identical for all six)
> - ★ Both the pre-redraw whole-directory backup and `test/Full_RLB.bak_20260813/` have been deleted by the user, so **what is on disk is the only copy**;
>   make a fresh whole-directory backup before changing anything

---

## 1. Current outputs

```
3_figure/Fig_sankey_ALL.{png,pdf}          <- proposed main figure (five species pooled, n=80,067)
3_figure/Fig_sankey_<species>.{png,pdf}    <- proposed for the SI (five figures, showing between-species differences)
```

Vector PDF with `pdf.fonttype=42` so the text stays editable; the font is Liberation Sans (there is no real
Arial on the server, matplotlib does not honour fontconfig aliases, and asking for "Arial" silently falls
back to DejaVu Sans, so **Liberation Sans must be named explicitly**).

The palette and layout are taken straight from `draw_rlb_workflow.py` and `STYLE_SPEC.md`, so the figures
are visually consistent with the already-finalized workflow diagram.
★ **Both masters live on the local WSL machine**: `/home/xiangyunpeng/Project/RepLibBuilder/figure_restyle/{workflow/,}`,
**not on qtp** (looking for them under `~/Project/RepLibBuilder` on the server will come up empty).
★ Liberation Sans was confirmed present on the server (`fc-list | grep -ci 'Liberation Sans'` = 12); re-check this on any other machine.

### Why the pooled version is the main figure

The node count of a Sankey diagram is set by the **aggregation parameters**, not by the number of species —
pooling all five still gives 45 left-hand nodes and 15 right-hand nodes; the only thing that changes is the
sample size behind the ribbon widths (20k → 80k). Pooling brings three advantages:
(1) the numbers carry more weight: 629 source-label combinations (503 distinct strings) → 109 canonical labels;
(2) no species has to be singled out, which sidesteps the "why rice in particular?" objection;
(3) Dfam grows from a few hundred entries in a single species to 5,822, which finally makes it visible in the figure.

---

## 2. Directory layout and reproduction

```
1_Sankey_diagram/
├── 1_trace/        identity mapping for every sequence, before vs after processing
│   ├── fetch_dfam_raw.py     re-extract the raw Dfam labels from famdb
│   ├── build_trace.py        build the master trace table (self-reconciling; exits 1 if it does not balance)
│   ├── dfam_raw_labels.tsv   output, 7,030 lines (header + 7,029 entries)
│   └── trace_table.tsv       output, 80,068 lines (header + 80,067 entries) = the complete five-species merged library
├── 2_aggregate/
│   ├── summarize_labels.py           size of the label space (source of the numbers quoted in the text)
│   ├── analyze_convergence.py        find where synonyms converge
│   ├── build_sankey_data.py          generate nodes/edges; species and aggregation convention are parameters
│   ├── check_parent_child_split.py   check for coexisting parent and child labels
│   └── sankey_<species|ALL>_{edges,nodes,meta}.tsv
└── 3_figure/draw_sankey.py + Fig_sankey_*.{png,pdf}
```

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh && conda activate repeat
cd .../Full_RLB/1_Sankey_diagram

python 1_trace/fetch_dfam_raw.py       # about 1 minute, needs the Dfam h5
python 1_trace/build_trace.py          # seconds

# main figure
python 2_aggregate/build_sankey_data.py ALL 8 14
(cd 3_figure && python draw_sankey.py ALL)

# the five SI figures. ★ zebrafish must use a larger right-end topM, do not copy 6 12 (reason below)
for sp in Arabidopsis Rice Corn Fruitfly; do
    python 2_aggregate/build_sankey_data.py $sp 6 12
    (cd 3_figure && python draw_sankey.py $sp)
done
python 2_aggregate/build_sankey_data.py Zebrafish 6 18
(cd 3_figure && python draw_sankey.py Zebrafish)
```

`build_sankey_data.py <species> <topN per source> <topM at right end>`:
the main figure uses `ALL 8 14` (named coverage 82.6% at the left end / 93.6% at the right);
single species use `6 12` (rice: 78.7% at the left). **Zebrafish must use `6 18`** — it has 89 canonical
labels, and `12` would push right-end Other up to 15.4%.
★ **Zebrafish was regenerated with `6 18` at 13:22 on 2026-08-14**: `right_named_frac` 0.8460 -> **0.9043**,
and right-end Other fell from 2,976 entries (15.40%) to 1,849 (9.57%).
**All six figures (zebrafish included) are final — do not regenerate them**: the backups are gone, so one
regeneration overwrites them with no way back.

The plotting code depends only on matplotlib plus the standard library and draws everything by hand
(PathPatch + CURVE4 Bézier ribbons). The server's `repeat` environment has no plotly / kaleido / pandas /
seaborn, and no ggalluvial either — do not count on them.

---

## 3. How the tracing works (technical core)

It relies on sequence IDs staying unchanged through RLB processing. Measured: **80,067 / 80,067 = 100%**
matched reversibly, with no exception across all 25 (species × source) combinations; the `in_only`,
`out_only` and `multi_out` lists are all empty.

Three things you have to know:

1. **Repbase is aligned by position, not looked up by ID.** After the `cat` there are duplicate entry names
   (567 across the five species), which RLB resolves with `_dupN`. `build_trace.py` reimplements
   `RepbaseFixer._apply_dedup`, generating the expected IDs in input order and then zipping them position by
   position; all five species agree (a mismatch exits 1 outright).

2. **The raw Dfam labels do not exist on disk.** RLB deletes the intermediate EMBL as soon as it finishes,
   and what sits in `01.public_db/Dfam/*_clean.fa` is already the canonical label **after normalization**.
   The fix is to re-extract from famdb using exactly the same convention as RLB:
   ```
   famdb.py -i <Dfam> families -f embl_meta -ad <taxid>      # ★ do not add -c
   ```
   The raw label lives on the two lines `CC   Type:` and `CC   SubType:`, joined into `Type/SubType`.
   parsed/kept for all five species match the actual RLB run entry for entry (512/409, 1914/1774, 1637/721, 1000/958, 1966/1960).

   ★ **The `temp_Dfam_raw.fa` produced by `--dfam_keep_tmp` does not contain the raw labels** — it is
   "before filtering", not "before normalization"; the source code writes the same already-normalized header
   to both `f_out` and `f_raw`. Only the EMBL carries the raw label.

3. **Merged-library headers must not be reverse-parsed by splitting on `_`.** Original IDs routinely contain
   underscores (`MuDR-N254_OS`, `TE_00000000_LTR`, `ltr-1_family-1`). Strip them using the known source
   prefix plus the known diagnostic tag instead. Empirical support: an original ID never contains `#`,
   never contains whitespace, never begins with another source's name, and a de novo original ID never
   begins with one of the diagnostic tag words.

   Also: **final-library headers are not byte-identical to merged-library ones**; the only difference is a
   trailing space (when a Dfam description is empty the header ends with one space, which `line.strip()` in
   `library_filter.py` swallows). After `rstrip()` they match 100%.

`trace_table.tsv` columns: `species / source / seq_id / raw_label / norm_label / diag_tag / in_final`.
With this table in hand, how the Sankey is drawn and at which level things are aggregated are purely
downstream decisions; changing the convention does not require rerunning anything upstream.

---

## 4. Key numbers

| Species | Sequences | Source-label combinations | Distinct strings | Canonical labels |
|---|---|---|---|---|
| Arabidopsis | 3,701 | 119 | 96 | 36 |
| Rice | 20,121 | 251 | 217 | 41 |
| Corn | 34,319 | 221 | 194 | 44 |
| Fruitfly | 2,599 | 133 | 95 | 38 |
| Zebrafish | 19,327 | 271 | 169 | **89** |
| **ALL** | **80,067** | **629** | **503** | **109** |

★ **The two conventions must never be conflated**: the "number of source-label combinations" scores the same
string once for every source in which it appears; the "number of distinct strings" is de-duplicated.
★ **Since the footnote was removed on 2026-08-14 the figure no longer prints either number**; 629 / 503 / 109
can only be carried by the Results text.
(The first version of the figure said "251 original label strings", which was wrong and has been corrected.)

Naming style of each source (pooled version):

| Source | Style | Evidence in the figure |
|---|---|---|
| Repbase | bare family names, no hierarchy | `Gypsy` 3,905 / `Copia` 2,387 / `MuDR` 1,389 / `hAT` 1,317 |
| EDTA | proprietary three-letter codes | `DNA/DTA` 4,383 / `DNA/DTC` 3,443 / `DNA/DTT` 2,973 / `MITE/DTA` 1,684 |
| HiTE | large numbers of entries with no label at all | `(no label)` 2,768 = **20.06%** of the whole library |
| RM2 | large numbers left unclassified | `Unknown` 3,594 + `LTR/Unknown` 1,272 |
| Dfam | canonical labels to begin with | `LTR/Gypsy` 1,673, most of them flowing straight through |

The three clearest cross-source merges:

★ These three are the ones where **cross-source merging is most visible**, not the thickest ribbons by entry
count. The thickest by count are `LTR/Gypsy 15,747` / `LTR/Unknown 8,482` / `DNA/hAT 8,453`. Do not collapse
the two into "the three thickest ribbons" when writing the text.

```
RC/Helitron       5,720   <- EDTA:DNA/Helitron 4,661 | Repbase:Helitron | Dfam,HiTE,RM2:RC/Helitron
DNA/PIF-Harbinger 5,498   <- EDTA:DNA/DTH 1,672 + MITE/DTH 1,572 | Repbase:Harbinger 947 | others:DNA/PIF-Harbinger
DNA/CMC           4,417   <- EDTA:DNA/DTC 3,838 | Repbase:EnSpm/CACTA 567
```

A whole batch of Repbase bare family names map one to one:
`Jockey`→`LINE/I-Jockey`, `Rex1`→`LINE/Rex-Babar`, `Tx1`→`LINE/L1-Tx1`,
`Loa`→`LINE/R1-LOA`, `BEL`→`LTR/Pao`, `Penelope`→`PLE/Unknown`.

---

## 5. ★ Three rules that must be followed when writing the text

**(1) Never write it as "N synonyms were unified".**
Of the 503 raw label strings, **314 occur exactly once**, and the great majority are malformed HiTE strings
(coordinate fragments used as labels). On top of that, **2,768 HiTE headers carry no `#` at all** — note that
the whole header lacks the `#`, rather than "the part after `#` being empty" as an older note claimed
(measured: the `endsWith#` count = 0; all of them are TIR candidates with a `Chr...` prefix).
The point has to be made at two levels: (i) RLB absorbs the malformed/empty labels of the source libraries and
keeps them from leaking into the final library; (ii) genuine cross-source synonyms are folded together.

**(2) Coexisting parent and child labels at the right end are not a defect — do not write them up as a bug.**
Pairs such as `DNA/CMC` with `DNA/CMC-EnSpm`, or `DNA/hAT` with `DNA/hAT-Ac`, number 45 in total.
The measured cause is that **the sources differ in the granularity of the information they carry**:
100% of the EDTA/HiTE/Repbase entries land on the parent class (their proprietary labels only go down to the
coarse class), whereas 100% of the Dfam/RM2 entries land on the child class (they emit RepeatMasker
subfamily-level labels to begin with). RLB cannot conjure finer information out of nothing, and forcing a
merge would only lose information. The caption needs to say so; do not present it as incomplete convergence.
For the criterion see `check_parent_child_split.py` (range of the child-class fraction across sources > 0.8).

**(3) Repbase's `_dupN`.** 567 duplicate entry names across the five species were resolved by RLB's numbering.
This has no effect on ribbon widths, which are counted per entry, but it is itself a piece of evidence for
namespace chaos; if it is to be mentioned in the text it needs its own explanation
(`merge_stats.json` does not record it — the only trace is a single `Verification passed` line in the step1 stdout).

---

## 6. To do

- [ ] **Figure caption.** By project rule a caption only describes the figure (panels, graphical elements,
      legend, symbol key); methods always go to Methods.
      Read the current Methods before drafting, to see what is already covered.
- [ ] **SI table**: `sankey_ALL_edges.tsv` is already the complete set of 172 edges and just needs converting
      to a booktabs table. The same goes for the single-species edges.tsv.
- [ ] Small nodes have no room for a label (threshold `h >= 0.50`; of the 45 left-end nodes in the main figure
      **16 carry no text**, together 5,291 entries = 6.6%). ★ This used to be stated in the footnote, and
      **that statement disappeared when the footnote was removed on 2026-08-14**;
      it must now go into the manuscript caption (the clause "nodes too narrow to label are left unlabelled"
      cannot be dropped), with the complete mapping left to the SI table.
- [ ] ★ **Do not run the four stray script copies in the root directory**: `build_sankey_data.py` locates its
      input by relative path, so running it from the root points at a non-existent
      `Full_RLB/1_trace/trace_table.tsv` and writes its outputs into the root.
      The four copies awaiting cleanup (`analyze_convergence.py` / `build_sankey_data.py` /
      `check_parent_child_split.py` / `summarize_labels.py`) are byte-identical to the originals under
      `2_aggregate/`; wait for the user's go-ahead before removing them. The same applies to the
      `__pycache__/` directories under each step directory.
