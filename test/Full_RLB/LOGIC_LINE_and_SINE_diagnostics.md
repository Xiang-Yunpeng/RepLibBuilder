# LINE and SINE diagnostics — the reasoning, laid out

**Written**: 2026-08-16  **Purpose**: to pin down the complete chain of reasoning behind this line of work, for later reference and for use when writing.
**Scope**: logic and conclusions only. The full method-level record lives in the README of each subdirectory; this document only gives pointers.

---

## 0. The logic in three steps (the skeleton of the main figure)

```
Step 1  RLB's own step1 report page              →  noticed that LINE and SINE from EDTA/RM2 look wrong
Step 2  one bidirectional blastn + bucket triage  →  systematically established what each of the three de novo tools gets wrong
Step 3  a separate remedy per error type          →  SINE: length filtering; LINE: completion from other sources
```

The heart of it: **the same two tools, two adjacent classes, errors running in exactly opposite directions**. SINE come out too long, LINE too short.
One can be rescued by filtering, the other cannot. This symmetry is the narrative pivot of the whole line.

---

## 1. Step one: how the problem surfaced

**No gold standard needed.** In RLB step1's `04.report/evaluation_report.{html,json}`, the
"Tool-Specific Quality Profiling" section carries one `TE Class x Count x Median x N50` table per tool, and
the numbers are sitting there in plain sight (this round, 2026-08-16, read directly from
`5_Post_Repair_Lengths` in the five species' `evaluation_report.json`):

| Zebrafish | HiTE | EDTA | RM2 |
|---|---|---|---|
| LINE median length (bp) | 4106.5 | **757** | **770** |
| SINE median length (bp) | **277** | **2321** | **3322.5** |

The same-direction anomaly for LINE is readable off the report in **5/5 species**:

| LINE median length (bp) | Arabidopsis | Rice | Zebrafish | Maize | Fruit fly |
|---|---|---|---|---|---|
| HiTE | 5524.5 | 4571 | 4106.5 | 5825 | 4360 |
| EDTA | 1400 | 1125 | 757 | 1686 | 1750 |
| RM2 | 1520 | 1299 | 770 | 1629 | **3372** |

★ **As it stands the report "has the data but raises no flag"**: the three tools are three independent cards stacked
one above another, the same class does not sit on the same row, and the user has to scroll and compare by hand;
there is no alerting mechanism at all; **and there is no length baseline from the public libraries** (`calculate_basic_metrics`
is called only for the three de novo tools — Repbase/Dfam never get their lengths computed).

The public-library baseline measured this round (add it to the report and the anomaly becomes self-evident at once):

| Zebrafish | LINE median | SINE median | SINE max |
|---|---|---|---|
| Repbase | 4196 | 359.5 | **590** |
| Dfam | 4678 | 320 | **590** |

Against that baseline, EDTA's LINE is 0.18x Repbase's and its SINE 6.5x.
★ Adding the baseline takes about 6-8 lines inside the per-line loop that already exists at `lib_merger.py:52-59` (it is already reading these two fasta files).

---

## 2. Step two: how the diagnosis was done

### 2.1 The raw material: one bidirectional blastn

query = the entries labelled `LINE` (or `SINE`) by each source, subject = that species' gold-standard library.
Parameters `-task blastn -evalue 1e-5 -word_size 11`, 15-column m6 output.
Script `5_check_LINE/0_bin/run_blastn.sh` (the SINE version differs only in the library name; the parameters are word-for-word identical).

### 2.2 The key: two denominators

For each query, HSPs are grouped by **the subject's class**, and the intervals are then merged in **two coordinate systems**:

| Quantity | Coordinate system | Denominator | Question it answers |
|---|---|---|---|
| `line_frac` / `sine_frac` | query | `qlen` (its own length) | **how much of** this sequence is LINE/SINE |
| `other_frac` | query | `qlen` | how much of it is **some other** known element |
| `any_frac` | query | `qlen` | how much of it **has an assignment** in the gold standard |
| `max_gold_cov` | **subject** | `slen` (full length of the gold entry) | what fraction of that real element it **covers** |

★ **The first three already existed in the SINE version; the fourth is new in the LINE version. This is where the whole methodology turns.**

### 2.3 Bucketing

SINE version (`classify_sine.py:233-250`), five buckets, if-elif on a first-match-wins basis:

```python
has_sine = sine_bp >= 80 or sine_frac >= 0.50
if has_sine and sine_frac >= 0.50:  return "A_true_SINE"      # true SINE
if has_sine and other_frac >= 0.50: return "B1_chimeric"      # chimeric: flanks belong to another element
if has_sine:                        return "B2_overextended"  # over-extended: flanks unaccounted for
if any_frac >= 0.50:                return "C_mislabeled"     # misclassified: a repeat, but not a SINE
return "D_unresolved"                                          # no assignment
```

The LINE version (`classify_line.py:389-409`) inserts one branch **at the very top**; everything else is word-for-word identical:

```python
if has_line and line_frac >= 0.50 and max_gold_cov < 0.50: return "E_truncated"  # truncated
```

`GOLD_COV_CUT = 0.50`, calibrated on the empirical gap seen in zebrafish (control HiTE Q25 = 0.989 vs EDTA/RM2 Q75 = 0.395/0.387);
the conclusion does not flip across the three sensitivity settings 0.30/0.50/0.70.

### 2.4 ★ Why it has to go in front of A, and why SINE needs no such bucket

**The query-side denominator treats "too long" and "too short" asymmetrically:**

```
SINE too long -- of a 2321 bp EDTA entry, only 300 bp is real SINE
    sine_frac = 300/2321 = 0.13 < 0.50  -> never reaches A, lands in B1/B2   caught automatically OK

LINE too short -- a 757 bp truncated EDTA fragment is real LINE end to end
    line_frac = 757/757  = 1.00 >= 0.50 -> the first branch already calls it A_true_LINE  missed NG
    max_gold_cov = 757/4196 = 0.18 < 0.50 -> switch the denominator and it becomes E_truncated  OK
```

The shorter the sequence, the closer `line_frac` gets to perfect. So carrying the SINE criterion over unchanged
produces a conclusion **that is the opposite of the truth**: in practice it calls 85.6% of zebrafish EDTA and 90.4% of RM2 "full length".

### 2.5 A hard invariant (usable to check that the figure is drawn correctly)

The preconditions of `E_truncated` are exactly those of `A_true_LINE` plus `max_gold_cov < 0.50`, so it is a strict subset of A:

> **strict A_true_LINE = gold A_true_LINE + gold E_truncated**, and the other four buckets have identical counts under either criterion set.

Measured: HiTE 89.4% = 82.4 + 7.0; EDTA 85.6% = 17.2 + 68.4; RM2 90.4% = 16.3 + 74.1.
`verify_line.py` carries this as a verification item; zero violations across the five species.

### 2.6 Three criteria from loose to strict (why "does it match at all" is not enough)

Zebrafish LINE entries, one and the same set of sequences (measured this round):

| Source | n | (1) any hit | (2) hit, dominant class is LINE | (3) tier-80, both sides >= 0.80 |
|---|---|---|---|---|
| Repbase | 393 | 100.0% | 99.7% | 100.0% |
| Dfam | 282 | 99.6% | 98.6% | 96.8% |
| HiTE | 332 | 100.0% | 88.9% | **88.9%** |
| EDTA | 265 | **97.0%** | 87.2% | **4.9%** |
| RM2 | 271 | **98.2%** | 90.0% | **7.4%** |

Ask only "does it match" and EDTA/RM2 sit at 97-98%, which would say "nothing wrong here".
Add "how much of it does it cover" and they drop straight to 4.9% / 7.4%, while HiTE does not drop at all.
**The (1)→(2) drop is misclassification, the (2)→(3) drop is truncation.**

### 2.7 Relation to the five benchmark dimensions of the manuscript

| Dimension | Name | What it evaluates | Denominator |
|---|---|---|---|
| A | BM_RM2 (aligned to Flynn 2020) | recovery of gold-standard families, Perfect/Good/Present | `gold_len` |
| B | BM_EDTA | base-level TP/FP/FN/TN → Sens/Prec/F1 | whole-genome bases |
| C | **BM_RLB** (in-house; no original paper to align to) | classification correctness (label right or wrong) | both-side coverage >= 0.80 as the gate |
| D | — | library-level efficiency: genome coverage / within-library redundancy / Unknown% | genome / library |
| E | BM_HiTE | element-level completeness `r = O/max(\|T\|,\|S\|) >= t` | the larger of the two sides |

Two correspondences have to be kept apart:

- **The one that shares the criterion is C**: `bm_rlb_tier80()` copies evalC's tier-80 word for word (ident >= 80% + both-side coverage
  each >= 0.80 + aln >= 80 bp, HSP-sum convention). `diff` between the SINE and LINE versions of that function is empty.
  ★ But evalC uses it only to pick out the best counterpart and then asks "is the label right"; **it never reports coverage**.
- **The one that evaluates the same thing is A**: its denominator is `gold_len`, and it asks "what fraction of the gold-standard family was recovered".
  `FULL_COV_CUT = 0.80` in panel (C) of the companion figure shares its ancestry with tier-80 but **looks only at the gold side**,
  and it reports union coverage and best-single-fragment coverage together, mapping exactly onto A's Present/Perfect structure —
  **panel (C) is in essence dimension A drilled down by class**. A and E aggregate at library level without splitting by class,
  which averages away the collapse in the LINE cell; only the drill-down localizes it.

★ Pitfalls when citing the three side by side: (a) the denominators differ — the diagnostic line takes only entries labelled LINE/SINE as
queries, whereas evalC's query is the whole library under test; (b) evalC applies a WHITELIST exclusion after pairing (Satellite is dropped),
`bm_rlb_tier80()` does not, which touches 2 entries in zebrafish;
(c) the `E_truncated` cutoff is 0.50 while panel (C)'s "full-length recovery" cutoff is 0.80 — do not conflate them.

---

## 3. Step three: how the three tools perform

### 3.1 LINE (all five species evaluable; data from `5_check_LINE/6_summary/summary_by_species.tsv`)

| Species | Source | n | Median length | Length / gold | Called complete | Called truncated |
|---|---|---|---|---|---|---|
| **Zebrafish** | HiTE | 332 | 4106 | 1.000 | **0.825** | 0.069 |
| gold 393 entries | EDTA | 265 | 757 | **0.281** | 0.174 | **0.683** |
| | RM2 | 271 | 770 | **0.292** | 0.166 | **0.738** |
| | *Repbase* | 393 | 4196 | 1.000 | 1.000 | 0.000 |
| | *Dfam* | 282 | 4678 | 1.000 | 0.986 | 0.000 |
| **Rice** | HiTE | 109 | 4571 | 1.270 | **0.651** | 0.138 |
| gold 90 entries | EDTA | 58 | 1125 | 0.665 | 0.293 | 0.259 |
| | RM2 | 57 | 1299 | 0.580 | 0.298 | 0.298 |
| | *Dfam* | 101 | **740** | **0.330** | 0.198 | **0.287** |
| **Maize** (thin) | HiTE | 91 | 5825 | 0.964 | **0.505** | 0.154 |
| gold 32 entries | EDTA | 23 | 1686 | 0.733 | 0.304 | 0.217 |
| | RM2 | 25 | 1629 | 0.442 | 0.240 | 0.400 |
| | *Dfam* | 36 | 1999 | 0.525 | 0.278 | 0.306 |
| **Fruit fly** (thin) | HiTE | 83 | 4360 | 0.959 | **0.940** | 0.048 |
| gold 44 entries | EDTA | 45 | 1750 | 0.525 | 0.422 | 0.556 |
| | RM2 | 64 | **3372** | **0.839** | **0.500** | **0.281** |
| | *Dfam* | 181 | 4708 | 0.990 | 0.691 | 0.243 |
| **Arabidopsis** (gold unusable) | HiTE | 20 | 5524 | 1.696 | 0.950 | 0.000 |
| | EDTA | 19 | 1400 | 2.465 | 0.526 | 0.000 |
| | RM2 | 26 | 1520 | 3.505 | 0.577 | 0.038 |

**HiTE has the highest called-complete rate in all five species (0.505–0.950).** This is the most robust result of the set.

### 3.2 SINE (only zebrafish is evaluable)

| Zebrafish | n | Median length | True-SINE rate |
|---|---|---|---|
| Repbase | 18 | 359.5 | 1.000 |
| Dfam | 15 | 320 | 0.933 |
| HiTE | 31 | 277 | 0.839 |
| EDTA | 40 | **2321** | **0.100** |
| RM2 | 48 | **3322.5** | **0.062** |

★ **In the other four species the SINE count from EDTA/RM2 is 0 entries** (Arabidopsis/rice genuinely produce none;
in maize/fruit fly the gold standard has 0 entries with class=SINE, so the pipeline guard aborts on purpose).
The SINE conclusion can only be stated for zebrafish.

### 3.3 ★ Two opposite directions (the pivot of the whole line)

Zebrafish bucket counts as measured (LINE taken from the gold criterion in `buckets_by_species.tsv`; SINE from `2_check_SINE/2_classify/buckets.tsv`):

| | n | True | **Truncated E** | Chimeric B1 | Over-extended B2 | Misclassified C | Unresolved D |
|---|---|---|---|---|---|---|---|
| **SINE** HiTE | 31 | 26 | — | 0 | 0 | 4 | 1 |
| **SINE** EDTA | 40 | 4 | — | **21** | 2 | 11 | 2 |
| **SINE** RM2 | 48 | 3 | — | **41** | 2 | 1 | 1 |
| **LINE** HiTE | 332 | 274 | 23 | 2 | 1 | 32 | 0 |
| **LINE** EDTA | 265 | 46 | **181** | 14 | 7 | 9 | 8 |
| **LINE** RM2 | 271 | 45 | **200** | 16 | 1 | 1 | 8 |

**All the SINE damage lands in `B1_chimeric` (built too long, dragging in another element); all the LINE damage lands in `E_truncated` (built too short).**
The same two tools, two adjacent classes, opposite directions — this is precisely why the box plots in those two neighbouring cells of panel (C) of the main figure run in opposite directions.

What is more, `C_mislabeled` for EDTA/RM2 on LINE amounts to just 9 and 1 entries (3.4% / 0.4%) —
**they got it right that this is a LINE, they simply did not build it out in full. This is a boundary error, not a class error.**

---

## 4. Step four: how the conclusions were reached

### 4.1 SINE: an upper length filter, at zero cost

Measured in `3_plot/0_data/p8_filter_scenarios.tsv` (zebrafish; EDTA+RM2 together 88 SINE entries, of which 7 true / 81 false):

| Scenario | Removed | False SINE eliminated | **True SINE killed by mistake** | False SINE escaping | Elimination rate |
|---|---|---|---|---|---|
| No filter | 0 | 0 | 0 | 81 | 0% |
| Drop all SINE | 88 | 81 | **7** | 0 | 100% |
| **Drop > 600 bp** | 72 | **72** | **0** | 9 | **88.9%** |
| Drop > 800 bp | 66 | 66 | 0 | 15 | 81.5% |
| Drop > 1000 bp | 61 | 61 | 0 | 20 | 75.3% |

**A 600 bp cap removes 88.9% of the false SINE without killing a single true SINE.**
★ The threshold has independent support: the SINE maximum in both public libraries **is exactly 590 bp in each case** (measured this round),
so 600 bp sits just above it — it was not picked out of thin air.
★ RLB's built-in `--filter_length "EDTA:SINE:max:600"` performs it directly; the user does not have to do anything by hand.

### 4.2 LINE: filtering does not work; completion from other sources is required

The books on a **lower** length filter (zebrafish, EDTA+RM2 together 536 entries, from the existing analysis):

| Lower bound | Kept | Truncated removed | Complete deleted by mistake | Gold families hit |
|---|---|---|---|---|
| No filter | 536 | — | — | **243** |
| >= 1000 bp | 160 | 318 | 34 | 99 (−59%) |
| >= 2000 bp | 88 | 367 | 51 | 55 (−77%) |
| >= 4000 bp | 38 | 381 | 71 | 29 (−88%) |

And of the 88 entries that `>= 2000 bp` keeps, **14 are still truncated** — length is not a sufficient criterion for truncation.
**Conclusion: the remedy for truncation is extension/rebuilding, not filtering.** For the user, the workable action is to switch to, or merge in, another source.

### 4.3 So is "rely on the other tools" actually reliable? (direct evidence added this round)

Up to this point every "containment rate" was **proxy evidence** projected through gold-standard coordinates. On 2026-08-16
we ran the library-to-library comparison directly: every LINE entry from EDTA/RM2 was blasted against HiTE's LINE library
and judged by Wicker 80-80-80 (coverage computed on the query side). Products in `7_containment_LINE/`.

| Species | n | No hit at all | Partial hit | **Contained by HiTE** | Containment rate |
|---|---|---|---|---|---|
| Arabidopsis | 45 | 34 | 3 | 8 | **17.8%** |
| Rice | 115 | 79 | 4 | 32 | **27.8%** |
| Zebrafish | 536 | 172 | 59 | 305 | **56.9%** |
| Maize | 48 | 18 | 5 | 25 | **52.1%** |
| Fruit fly | 109 | 9 | 28 | 72 | **66.1%** |

Three ways to read this:

1. **"Always contained by HiTE" does not hold**, with a gradient of 17.8%–66.1% across the five species.
2. **The distribution is strongly bimodal**: either cov >= 0.8 or no hit at all; the intermediate zone (0.5–0.8) totals just 33 entries
   across all five species. That says there is no "partially homologous" grey area — HiTE either has the full-length version of the family, or has nothing at all.
3. **What is contained is mostly the truncated versions**: of zebrafish's 305 contained entries, **236 (77%) are called E_truncated**.
   This directly confirms the claim that until now rested only on proxy evidence — what EDTA/RM2 hand over are truncated copies of the same families, and the full-length versions are in HiTE's hands.

★ **"No hit" does not mean "unique contribution".** Cross-tabulated with `bucket_gold`:

| Species | No-hit n | of which true LINE | truncated fragments | mislabelled/other |
|---|---|---|---|---|
| Arabidopsis | 34 | **14** | 1 | 19 |
| Rice | 79 | **18** | 17 | 44 |
| Zebrafish | 172 | **12** | 122 | 38 |
| Maize | 18 | **1** | 4 | 13 |
| Fruit fly | 9 | **0** | 5 | 4 |

Genuine "true LINE that HiTE does not have at all" comes to only **45 entries** across the five species.
So the recommendation "complete LINE from other sources" is workable, **and the price is a quantifiable 45 entries**.

---

## 5. ★ Limitations that must be stated alongside

1. **The SINE line rests on n=1 species.** EDTA/RM2 have only ever produced SINE in zebrafish; the zebrafish gold standard holds
   just 18 SINE entries, and they are highly homologous to one another (not 18 independent families). The main text can only say "in the single evaluable species".
2. **The five species are not homogeneous on the LINE line.** The truncation signal varies continuously from zebrafish (EDTA 0.683 / RM2 0.738)
   to fruit fly RM2 (0.281, whose median length of 3372 is already closing on HiTE's 4360). Writing "systematic truncation" requires disclosing the fruit fly RM2 exception.
3. **Truncation is not exclusive to de novo tools.** In rice, Dfam has a length ratio of 0.330 and a truncation rate of 0.287 (**worse than EDTA in the same species**),
   with 0.306 in maize and 0.243 in fruit fly. Dfam is a curated library. The framing has to be narrowed to "certain libraries run short in certain species".
4. **The only clean gold standard happens to carry the weakest signal.** The zebrafish gold standard is Repbase itself (a self-hit identity;
   the Repbase row can serve only as a scale bar); Arabidopsis TAIR10 is copy-level annotation, so its gold side is unusable; maize (32 entries) and fruit fly (44 entries) are
   thin_gold and must be down-weighted; **only rice has a clean consensus-library gold standard**, and rice's signal is intermediate while Dfam there is worse than EDTA.
   See `4_SINE_multispecies/CORRECTION_control_library_independence_20260815.md`: the narrative has to be a "health check", not a "scorecard".
5. **★ The HiTE column is contaminated by RLB relabelling.** The 332 zebrafish "HiTE LINE" entries broken out by RLB diagnostic tag (measured this round):

   | RLB tag | n | Complete | Truncated | Misclassified | Median length | Meaning |
   |---|---|---|---|---|---|---|
   | Confirmed | 239 | 236 | **0** | 2 | 5238 | HiTE called it LINE, TEsorter confirmed |
   | Unverified | 32 | 29 | **0** | 3 | 1104 | no domain evidence, original label kept |
   | Recovered | 42 | 8 | **19** | **15** | 412 | HiTE originally said **Unknown**, RLB **filled it in** as LINE |
   | Corrected | 19 | 1 | **4** | **12** | 397 | HiTE called it **another class**, RLB **force-changed** it to LINE |

   **Of the 271 entries HiTE natively labelled LINE: 0 truncated, 5 misclassified (1.8%), median length 5238 bp.**
   The 23 truncated + 27 misclassified entries under the current convention **all fall inside the 61 entries that RLB relabelled or filled in.**
   Splitting those 19 Corrected entries by their original HiTE module: TIR 13, LTR 3, Denovo_Non_LTR 3.
   → The earlier statement "HiTE's defect can be localized to the TIR module" must be corrected to "**RLB relabelled HiTE's TIR output as LINE**".
   → It also exposes problems in two RLB rules: Corrected is right 1 time in 19; Recovered succeeds on long entries and
     fails on short ones (the median length of the whole group is only 412 bp), so a length/completeness gate is missing.
   ★ **This item has not yet been recomputed for the five species**; the HiTE rows in table 3.1 above are still on the mixed convention.
6. **Boundaries of the containment test**: the criterion is query-side coverage, which runs in the opposite direction to RLB step2's `-aL 0.8` (long-sequence side);
   the Arabidopsis bucket cross-tabulation must be down-weighted; maize/fruit fly have small entry counts, so the proportions are unstable.

---

## 6. How the four panels of the companion figure map onto this logic

`6_plot_LINE/1_figure/Fig_LINE_truncation.pdf`, 170.0 x 121.9 mm.
★ **(A)(B)(C) are zebrafish only; only (D) spans the five species.**

| Panel | Content | Section here |
|---|---|---|
| A | LINE length scatter for the three tools + gold median 4196 / IQR 2449–5484 | §1 stating the problem |
| B | Buckets, strict vs gold side by side, with a vertical dotted line marking the hard invariant | §2.3–2.5 the methodological core |
| C | End-to-end recovery rate of gold-standard LINE (gold side >= 0.80) | §2.7 = dimension A drilled down by class |
| D | Cross-species truncation rate, five species | §3.1 |

★ If the containment test of §4.3 is to be added, the suggestion is to make it **panel (E), a five-species stacked bar chart**:
one group per species, stacking the four segments "contained / partial hit / no hit-true LINE / no hit-not true LINE".
It is the **only direct evidence in the whole figure that does not pass through the gold standard**, and it plugs exactly the methodological gap
left by the Repbase self-hit circularity in panel (C).
**Not started yet; waiting on the layout decision.**

---

## 7. Where the numbers come from

| Content | Source | Status |
|---|---|---|
| step1 report lengths | `<Species>/1_RLB/step1/step1_result/04.report/evaluation_report.json` | read directly this round |
| public-library length baseline | `01.public_db/{Repbase,Dfam}/*.fa` | **measured this round** (not in the report) |
| LINE five-species metrics | `5_check_LINE/6_summary/summary_by_species.tsv` | existing product |
| LINE buckets | `5_check_LINE/6_summary/buckets_by_species.tsv` | existing product |
| SINE five-species metrics/buckets | `4_SINE_multispecies/6_summary/`, `2_check_SINE/2_classify/buckets.tsv` | existing product |
| SINE length-filter scenarios | `3_plot/0_data/p8_filter_scenarios.tsv` | existing product |
| comparison of the three criteria | `5_check_LINE/3_Zebrafish/2_classify/{coverage,bm_rlb_tier80}.tsv` | **measured this round** |
| containment test | `7_containment_LINE/` | **newly run this round** |
| HiTE relabelling breakdown | the `diag_tag` column of `5_check_LINE/3_Zebrafish/2_classify/coverage.tsv` | **measured this round** (zebrafish only) |
| LINE lower-bound length-filter books | computed on the fly in the previous session, never persisted | ★ must be re-run before citing |

## 8. Full record per directory

| Directory | Content |
|---|---|
| `2_check_SINE/README.md` | SINE, single species; §3.5 blind spots in RLB's rules, §4 twelve limitations |
| `4_SINE_multispecies/README.md` | SINE across species, `CORRECTION_control_library_independence_20260815.md` |
| `5_check_LINE/README.md` | LINE, five species; §2.1 why copying the criterion over fails, §2.3 cutoff calibration, §4 nine pitfalls |
| `6_plot_LINE/README.md` | companion figure; §3 the 14 points the figure caption must state |
| `7_containment_LINE/README.md` | containment test (newly created this round) |
| `3_plot/README.md` | main figure A–G |
| working-progress notes (not distributed here) | resume entry point |
