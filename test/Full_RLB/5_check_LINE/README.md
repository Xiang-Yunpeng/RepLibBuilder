# 5_check_LINE — Gold-standard comparison of the LINE labels (five species)

**What this does**: ports the "label health check" pipeline of `2_check_SINE` / `4_SINE_multispecies`
to **LINE** and runs it on all five model species. **But the criteria cannot be carried over
unchanged** — the SINE criteria were designed for over-extension, and are structurally blind to the
truncation seen in LINEs. This directory therefore produces two sets of buckets: the carried-over
version as the baseline, and the gold-side extended version for the conclusions.

**Date**: 2026-08-15  **Environment**: BLAST+ 2.12.0+ (`/usr/bin`, the same binary as `2_check_SINE`)
+ conda base python 3.12.2

**The conclusion in one sentence**: the entries EDTA / RM2 label `LINE` **are not misclassified —
they are built too short**: in zebrafish their length is only **0.281 / 0.292** of their homologous
gold-standard entries, and only **4.3%** of the gold-standard LINEs can be recovered full length by a
single fragment (HiTE 74.3% / Dfam 80.2%); carrying the SINE criteria over unchanged would judge
85.7% / 90.4% of them "genuine LINEs", precisely because those criteria cannot see truncation.

---

## 0. ★ The premise: this round measures "completeness", not "authenticity"

The SINE round asked **whether the things labelled SINE really are SINEs**, and the failure mode was
over-extension: EDTA/RM2 stretch a genuine 300 bp SINE out to several kb, the extra bases belong to
some other class, `sine_frac` is diluted below 0.1, and every case is caught.

The LINE round asks **whether the things labelled LINE are complete LINEs**, and the failure mode is
truncation. As criteria, the two are mirror images:

| | SINE (over-extended) | LINE (truncated) |
|---|---|---|
| query-side ratio `*_frac` | diluted, **low** → the criterion catches it | the fragment lies entirely inside the gold entry, **close to 1.0** → the criterion misses it |
| extra flanks | present; that is exactly what B1/B2 describe | **absent**, `other_frac` tends to 0 |
| the frame of reference that matters | the query's own length | **the length of the gold-standard entry** |

So "using the same method" has to be split into two layers here: **the pipeline, the parameters and
the conventions are all carried over unchanged** (extraction criterion, blastn parameters, tier-80
convention, tie rule, guard structure — not one character altered), **while the bucketing criteria
alone gain one gold-side dimension**; otherwise the conclusion obtained would be the opposite of the
truth. This directory writes the results of both sets of criteria side by side in the same table and
lets the measured counts speak for the size of the difference (see §3.1).

---

## 1. How to reproduce

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh
conda activate base

D=/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/5_check_LINE

bash    $D/0_bin/check_blastn_params.sh                  # first verify the blastn params are character-identical to the SINE version
bash    $D/0_bin/run_all.sh                              # run all five species; also accepts run_all.sh Zebrafish
python3 $D/0_bin/summarize.py $D/0_bin/species.tsv $D $D/6_summary
```

The correspondence between species, merged library and gold standard is written in
`0_bin/species.tsv` (to change species, change only that table).
The full log for each species is at `<species directory>/run.log`, and the independent verification
log at `<species directory>/4_verify/verify.log`.

**Runtime**: bidirectional blastn over all five species takes **53 seconds** in total (zebrafish is
the largest: 1,543 queries / 4.54 Mb against a 7.5 Mb gold standard, m6 35,910 lines, 22 seconds).
Triage and verification take seconds. A full rerun takes under two minutes.

### Relationship to the SINE directory

The python scripts under `4_SINE_multispecies/0_bin/` are **symlinks** into `2_check_SINE/`.
This directory has **no symlinks**; it is a separate copy — because the criteria had to change
(see §0), and reusing via symlinks would contaminate the already-finalized SINE results.
The algorithmic parameters of `run_blastn.sh` are character-for-character identical to the SINE
version, which `check_blastn_params.sh` verifies automatically (see §2.4).

### Verifications already run

`verify_line.py` recomputes everything **via a different implementation path from the object being
verified** (position-set method vs interval-merging method), with **0 failed checks** in all five
species. The three most important checks:

| Check | Result |
|---|---|
| `line_bp` / `other_bp` / `any_bp` recomputed entry by entry with the position-set method | 0 discrepancies |
| `max_gold_cov` / `gold_len` / `gold_len_ratio` / `n_gold_line_hits` recomputed independently | 0 discrepancies |
| **every row bucketed `E_truncated` has `bucket_strict` = `A_true_LINE`** | 0 violations (proving that E really is carved out of A, i.e. that the "insert before A" implementation is correct) |
| **the number of A entries under strict == A + E under gold** | holds in all five species (e.g. rice 311 = 220 + 91) |
| extraction completeness + PLE/Retroposon not wrongly included | passed |
| rows with `has_partner=YES` all have `gold_cov` ≥0.80 | 0 violations; the observed range is clamped by the threshold to [0.821, 1.000], confirming pitfall 3 of §4 |

`check_blastn_params.sh`: the algorithmic parameters are **character-for-character identical** to
`2_check_SINE/1_blastn/run_blastn.sh`; the only excluded path lines are 4 occurrences of
`sine`→`line` renaming.

---

## 2. Criteria

### 2.1 ★ Why the carried-over version fails (the most important methodological result of this round)

In the bucketing criteria of `classify_sine.py`, every ratio has `qlen` (the query's own length) as
its denominator:

```
has_sine = (sine_bp >= 80) OR (sine_frac >= cut)
1. has_sine AND sine_frac >= cut     -> A_true_SINE
2. has_sine AND other_frac >= 0.50   -> B1_chimeric
3. has_sine                          -> B2_overextended
4. any_frac >= 0.50                  -> C_mislabeled
5. otherwise                         -> D_unresolved
```

Substitute LINE for SINE and a truncated 757 bp fragment goes through it like this: it lies 100%
inside some gold-standard LINE, so `line_frac ≈ 1.0` → **the first branch judges it A_true_LINE
outright**; `other_frac ≈ 0`, so B1 does not fire and B2 is never reached.
**A truncation has been judged a "genuine LINE".**

This is not a thought experiment but a measurement (zebrafish, carried-over version `bucket_strict`):

| Source | n | judged A_true_LINE | fraction |
|---|---|---|---|
| EDTA | 265 | 227 | **0.857** |
| RM2 | 271 | 245 | **0.904** |

The carried-over version would conclude that "nine tenths of the EDTA/RM2 LINEs are genuine LINEs" —
the opposite of what is actually the case.

Two more SINE-specific calibrations lose their meaning on LINEs; recorded here as well
(**deliberately left unchanged in the code**, because changing them would stop `bucket_strict` from
being a baseline):

- `LINE_BP_MIN = 80`: 80 bp is only **1.9%** of the median gold-standard LINE length (4,196 bp in
  zebrafish), so the threshold is toothless. On SINEs it amounts to a quarter to a half of a genuine
  SINE, an order of magnitude that makes sense.
- The "observed gap" calibration behind `LINE_FRAC_CUT = 0.50` (for SINE: control group Q25 0.836 vs
  EDTA/RM2 Q75 0.210) does not exist for LINE — truncated fragments and the control group crowd into
  the same end of the `line_frac` range, and the bimodality disappears.

### 2.2 The two sets of criteria

`classify_line.py` emits two columns in a single run, directly comparable side by side in
`coverage.tsv`:

- **`bucket_strict`**: the SINE criteria carried over character for character (only SINE → LINE),
  used as the baseline;
- **`bucket_gold`**: inserts an `E_truncated` before A; all other branches are character-for-character
  identical to strict:

```
E_truncated:  has_line AND line_frac >= cut AND max_gold_cov < GOLD_COV_CUT
```

★ **It must be inserted before A**, otherwise A swallows it (a truncated fragment's `line_frac` is
precisely what is close to 1.0). The verification script treats "every row bucketed E_truncated has
`bucket_strict` = A_true_LINE" as a hard invariant and checks it.

`max_gold_cov` = the maximum coverage fraction this query achieves against **any single**
gold-standard LINE. Taking the max rather than the best hit is a deliberately **conservative** choice:
as long as it covers any genuine LINE well, it does not count as truncated. That direction works
against the "truncated" conclusion, which is what makes the conclusion stronger.

### 2.3 How `GOLD_COV_CUT` was calibrated

By the same "find the observed gap" procedure used to set 0.50 in the SINE version. The calibration
uses **zebrafish** — of the five species it is the only one whose reference set is both deep and a
consensus library (393 gold-standard LINEs, median 4,196 bp). Measured in `gold_cov_dist.tsv`:

| Source | Q25 | median | Q75 |
|---|---|---|---|
| HiTE (control) | **0.989** | 0.999 | 1.000 |
| Dfam (control) | 1.000 | 1.000 | 1.000 |
| EDTA | 0.138 | 0.238 | **0.395** |
| RM2 | 0.133 | 0.226 | **0.387** |

The gap runs **[0.395, 0.989]** with no samples piling up in between; 0.50 falls inside it, and it
matches the value of `SINE_FRAC_CUT` in the SINE version, so the tables from the two pipelines can be
read side by side.

**The conclusion does not depend on the cutoff** (`threshold_sensitivity.tsv`, zebrafish
`E_truncated` counts):

| Cutoff | Repbase | Dfam | HiTE | EDTA | RM2 |
|---|---|---|---|---|---|
| 0.30 | 0 | 0 | 23 | 139 | 145 |
| 0.50 | 0 | 0 | 23 | **181** | **200** |
| 0.70 | 0 | 4 | 27 | 205 | 221 |

Even at the most permissive 0.30 level, more than half of EDTA/RM2 are still judged truncated
(139/265, 145/271); the control group barely moves across all three levels.

### 2.4 Item-by-item comparison with the SINE version (what changed and what did not)

| Item | SINE version | LINE version | Notes |
|---|---|---|---|
| extraction criterion | strict equality `cls != "SINE"` | strict equality `cls != "LINE"` | same formulation. **PLE and Retroposon are separate classes in this system and cannot be wrongly included** (measured — PLE: 48 entries in the zebrafish merged library / 5 maize / 1 rice; Retroposon: 26 rice / 5 zebrafish / 3 Arabidopsis); the verification script checks this explicitly |
| blastn parameters | `-task blastn -evalue 1e-5 -word_size 11` | **character-for-character identical** | `check_blastn_params.sh` diffs automatically; zero differences measured |
| tier-80 convention | summed ident, coverage ≥0.80 on both sides | **not one character changed** | kept for side-by-side comparability with the evalC benchmark; ★ on LINEs this table produces `has_partner=NO` across the board, see §4 pitfall 3 |
| tie rule | ties resolved to non-SINE | ties resolved to non-LINE | same direction. It is **conservative** with respect to this round's conclusion: handing ties to non-LINE only weakens the "they are LINEs" side |
| guard | abort if the gold standard has 0 entries of that class | same, **plus a thinness warning** | in the LINE version all five species are >0, so the guard never fires; but maize (32 entries) and fruit fly (44) count as thin reference sets, flagged by the new `thin_gold` column |
| `bp_<class>` columns | 9 classes | **10 classes, Retroposon added** | affects traceability only; it takes no part in any criterion, so it does not compromise the "carried-over" character of `bucket_strict` |
| reverse m6 | generated but **read by nobody in the whole repo** | **actually put to use**, to build the gold-side aggregate table | see §3.3; this is the most direct form of evidence for truncation |
| buckets | five | five + `E_truncated` | see §2.2 |

---

## 3. Results

### 3.1 Main result: carried-over vs extended (`6_summary/summary_by_species.tsv`)

`A_carried` = `frac_A_strict`, `A_extended` = `frac_A_gold`, `E_truncated` = `frac_E_truncated`,
`length ratio` = `med_gold_len_ratio` (median of query length / the length of its best gold-standard
LINE).

| Species | Source | n | median length | A_carried | A_extended | **E_truncated** | gold coverage | **length ratio** |
|---|---|---|---|---|---|---|---|---|
| Zebrafish | Repbase | 393 | 4,196 | 1.000 | 1.000 | 0.000 | 1.000 | 1.000 |
| Zebrafish | Dfam | 282 | 4,678 | 0.986 | 0.986 | 0.000 | 1.000 | 1.000 |
| Zebrafish | HiTE | 332 | 4,106 | 0.895 | 0.825 | 0.069 | 0.999 | 1.000 |
| Zebrafish | **EDTA** | 265 | **757** | 0.857 | **0.174** | **0.683** | 0.238 | **0.281** |
| Zebrafish | **RM2** | 271 | **770** | 0.904 | **0.166** | **0.738** | 0.226 | **0.292** |
| Fruitfly | Repbase | 57 | 4,682 | 0.947 | 0.930 | 0.018 | 1.000 | 1.000 |
| Fruitfly | Dfam | 181 | 4,708 | 0.934 | 0.691 | 0.243 | 0.970 | 0.990 |
| Fruitfly | HiTE | 83 | 4,360 | 0.988 | 0.940 | 0.048 | 0.966 | 0.959 |
| Fruitfly | **EDTA** | 45 | **1,750** | 0.978 | 0.422 | **0.556** | 0.434 | **0.525** |
| Fruitfly | RM2 | 64 | 3,372 | 0.781 | 0.500 | 0.281 | 0.647 | 0.839 |
| Rice | Repbase | 161 | 3,451 | 0.683 | 0.590 | 0.093 | 0.737 | 1.264 |
| Rice | **Dfam** | 101 | **740** | 0.485 | 0.198 | **0.287** | 0.201 | **0.330** |
| Rice | HiTE | 109 | 4,571 | 0.789 | 0.651 | 0.138 | 0.873 | 1.270 |
| Rice | **EDTA** | 58 | **1,125** | 0.552 | 0.293 | 0.259 | 0.445 | **0.665** |
| Rice | **RM2** | 57 | **1,299** | 0.596 | 0.298 | 0.298 | 0.486 | **0.580** |
| Corn | Repbase | 659 | 5,829 | 0.126 | 0.086 | 0.039 | 0.094 | 0.978 |
| Corn | Dfam | 36 | 1,999 | 0.583 | 0.278 | 0.306 | 0.282 | 0.525 |
| Corn | HiTE | 91 | 5,825 | 0.659 | 0.505 | 0.154 | 0.558 | 0.964 |
| Corn | **EDTA** | 23 | **1,686** | 0.522 | 0.304 | 0.217 | 0.240 | **0.733** |
| Corn | **RM2** | 25 | **1,629** | 0.640 | 0.240 | 0.400 | 0.325 | **0.442** |
| Arabidopsis | all sources | — | — | — | — | — | — | — |

★ **The gold-side columns of the entire Arabidopsis row are unusable**, `gold_side_usable=NO`;
the reason is in §4 pitfall 1, and the numbers are not listed here.
★ **Maize and fruit fly have `thin_gold=YES`** (only 32 / 44 gold-standard LINEs), so their ratios
should be discounted when read; see §4 pitfall 2.

**The difference between the carried-over and the extended version** (zebrafish EDTA 0.857 → 0.174,
RM2 0.904 → 0.166) is exactly "the part the carried-over criteria cannot see" — the measured size of
the blind spot described in §2.1.

### 3.2 Length ratio: the most directly readable column

`med_gold_len_ratio` measures "how much too short" directly. In zebrafish:

- The controls Repbase / Dfam / HiTE are all **1.000** (the same length as their homologous
  gold-standard entries)
- **EDTA 0.281 / RM2 0.292** — only about three tenths of the element was built

All five species point the same way (EDTA 0.281–0.733, RM2 0.292–0.839), Arabidopsis excepted
(see pitfall 1).

**What this looks like entry by entry** (the first 6 zebrafish EDTA entries judged `E_truncated`,
taken from `coverage.tsv`):

| Query sequence | qlen | `line_frac` | best gold-standard LINE | gold length | `max_gold_cov` | length ratio | carried-over verdict |
|---|---|---|---|---|---|---|---|
| `EDTA_Unverified_TE_00007787#LINE/L1` | 3,472 | **1.000** | `Repbase_L1-11_DR#LINE/L1` | 7,324 | 0.495 | 0.474 | A_true_LINE |
| `EDTA_Confirmed_TE_00007693#LINE/L1` | 3,353 | 0.899 | `Repbase_REP-4_DR#LINE/Unknown` | 9,661 | 0.320 | 0.347 | A_true_LINE |
| `EDTA_Unverified_TE_00007514#LINE/Unknown` | 2,820 | 0.530 | `Repbase_L1-5_DR#LINE/L1-Tx1` | 5,551 | 0.177 | 0.508 | A_true_LINE |
| `EDTA_Unverified_TE_00007761#LINE/L1` | 2,686 | 0.561 | `Repbase_L1-90_DR#LINE/L1` | 4,207 | 0.339 | 0.638 | A_true_LINE |
| `EDTA_Confirmed_TE_00007525#LINE/L2` | 2,098 | 0.999 | `Repbase_CR1-2_DR#LINE/CR1` | 4,238 | 0.417 | 0.495 | A_true_LINE |
| `EDTA_Unverified_TE_00007674#LINE/L1-Tx1` | 2,076 | **1.000** | `Repbase_Tx1-43_DR_dup2#LINE/L1-Tx1` | 5,494 | 0.381 | 0.378 | A_true_LINE |

The first row is the archetype: **every single base** of this 3,472 bp sequence falls inside a
gold-standard LINE (`line_frac` = 1.000), so the carried-over criteria judge it `A_true_LINE` without
hesitation; but the `L1-11_DR` it corresponds to is 7,324 bp, and it covers only **49.5%** of it.
**The class label is right, the subfamily matches too (L1→L1, L1-Tx1→L1-Tx1); what is wrong is the
boundaries — only half the element was built.** That is what this round set out to measure, and
exactly what the carried-over criteria are bound to miss.

### 3.3 ★ Gold-side aggregation: how much of each gold-standard LINE is covered (`3_gold_side/`)

This is the most compelling form of evidence for truncation, and it is what **that wasted reverse m6**
in the SINE pipeline was good for. The question is turned around: instead of asking "what is this
sequence of yours", ask "**given a genuine LINE, how completely can your library reconstruct it?**"

Zebrafish (`gold_side_summary.tsv`, 393 gold-standard LINEs):

| Source | gold LINEs touched | median cov_union | median cov_best | **full-length recovery** | **as a fraction of all gold LINEs** |
|---|---|---|---|---|---|
| Repbase | 393 (100%) | 1.000 | 1.000 | 393 | **1.000** |
| Dfam | 384 (97.7%) | 1.000 | 1.000 | 315 | **0.802** |
| HiTE | 386 (98.2%) | 0.999 | 0.998 | 292 | **0.743** |
| **EDTA** | 368 (93.6%) | **0.344** | 0.256 | **17** | **0.043** |
| **RM2** | 372 (94.7%) | **0.344** | 0.275 | **17** | **0.043** |

("Full-length recovery" = there exists a single fragment whose coverage of that gold entry is ≥0.80;
the threshold has the same origin as `MIN_COV` in tier-80.)

**How to read it**: EDTA/RM2 **do touch 94% of the gold-standard LINEs** (so it is not that they
"cannot find LINEs"), but they cover only about **one third** of each of them, and only **4.3%** can
be recovered full length by a single fragment.
That is: **not a detection failure, and not a misclassification, but only ever a small piece of each
element.**

The full-length recovery rate (`frac_full_of_all`) points the same way in the four species where the
gold side is usable:

| Species | Repbase | Dfam | HiTE | **EDTA** | **RM2** |
|---|---|---|---|---|---|
| Zebrafish | 1.000 | 0.802 | 0.743 | **0.043** | **0.043** |
| Rice | 0.656 | 0.122 | 0.522 | **0.100** | **0.144** |
| Corn (thin) | 0.781 | 0.219 | 0.625 | **0.125** | **0.188** |
| Fruitfly (thin) | 0.932 | 0.955 | 0.705 | **0.477** | **0.523** |

In all four species EDTA/RM2 come out consistently below HiTE. ★ In rice and maize, **Dfam is equally
low** (0.122 / 0.219), consistent with §3.4.

**The Arabidopsis version of this table is the counter-example, and it shows exactly why its gold side
is unusable**: on the face of it Repbase recovers 0.587 full length and EDTA 0.189, which looks
usable; but the `n_full_shortgold` column shows that of those "full-length recoveries",
**498/849** for Repbase and **194/273** for EDTA are carried by short entries with `gold_len < 500 bp`,
and `med_gold_len_covered` is only 354–476 bp. What is being recovered are copies that were already
fragmentary, not complete LINEs.

### 3.4 It is not only EDTA/RM2

`Dfam` has a length ratio of **0.330** in rice (median 740 bp) with a truncation rate of 0.287, and
0.525 in maize — shorter even than EDTA/RM2 in the same species. The manuscript must not present
"LINEs too short" as a defect unique to EDTA/RM2; at minimum, Dfam's behaviour in rice and maize has
to be reported alongside. (Dfam in zebrafish is 1.000 and has no such problem; the difference is that
in those two species 100% of the Dfam entries retrieved are uncurated DR entries, see
`4_SINE_multispecies/CORRECTION_control_library_independence_20260815.md`.)

### 3.5 Relationship to the SINE round

Together the two rounds are two sides of the same thing, and can be written side by side into one
narrative:

| | the SINE round | the LINE round |
|---|---|---|
| the defect in EDTA/RM2 | **stretches** short elements (median 2.3 / 3.3 kb, while genuine SINEs are only 164–590 bp) | **shortens** long elements (median 757 / 770 bp, while genuine LINEs have a median of 4.2 kb) |
| where the bases go | 79% belong to a different class (misclassified) | correctly assigned, but covering only 1/3 of the gold entry (incomplete) |
| HiTE | 0.73–0.86 judged genuine SINE across three species | zebrafish 0.825, fruit fly 0.940 judged genuine LINE; full-length recovery 74.3% |

**What they have in common is that the boundaries are wrong**: one set too wide, the other too narrow.

---

## 4. Pitfalls

1. **★★ The Arabidopsis gold standard is a copy-level annotation, not a consensus library — every
   gold-side metric is unusable in that species.**
   TAIR10 has 31,189 entries in total, of which 1,447 are LINEs, but their **median is only 302 bp,
   67% are shorter than 500 bp, and the shortest is 10 bp**.
   A 1,400 bp EDTA "LINE" can of course cover a 302 bp gold-standard fragment full length — and
   indeed, in Arabidopsis `med_max_gold_cov` is 0.982–1.000 for every source while
   `med_gold_len_ratio` is on the contrary **greater than 1 throughout**
   (Repbase 1.986 / Dfam 1.497 / HiTE 1.696 / EDTA 2.465 / RM2 3.505),
   i.e. "the query sequences are generally longer than the gold-standard entries", and in that
   direction truncation simply cannot be measured.
   **Using it as a "completeness" reference would give the false conclusion that nobody truncates
   anything** (measured Arabidopsis `frac_E_truncated`:
   Repbase 0.000 / HiTE 0.000 / EDTA 0.000 / RM2 0.038 — contradicting "EDTA/RM2 truncate everywhere
   else"; the contradiction comes from the frame of reference, not from the data).
   `summarize.py` flags this automatically with a data-driven criterion: a median gold-standard LINE
   length < 500 bp sets `gold_side_usable=NO`
   (measured, only Arabidopsis triggers it; rice 1,991 / zebrafish 4,196 / maize 6,588 / fruit fly
   4,662 are all judged YES).
   The query-side results for Arabidopsis (buckets, coverage decomposition) remain valid; it is only
   those gold-side columns that cannot be cited.

2. **★ Maize's 32 and fruit fly's 44 gold-standard LINEs count as thin reference sets**
   (`thin_gold=YES`).
   In the SINE round those two species had **0** gold-standard SINEs, the guard fired at once and
   stopped — which was in fact the safe outcome; in the LINE round the guard never fires, so the
   pipeline **runs to completion silently and produces a table that looks perfectly normal**.
   The consequence of thinness is that `D_unresolved` becomes indistinguishable from genuine
   mislabelling.
   A typical example: **maize Repbase has a `frac_A_strict` of only 0.126 and a median gold coverage
   of 0.094** — that is not a problem with Repbase; it is that the maize gold standard has only 32
   LINEs, while the Repbase portion of the merged library is the full Poaceae set of 659 entries
   (mixing in wheat, sorghum and sugarcane), the vast majority of which simply have no counterpart in
   the gold standard.

3. **★ On LINEs the tier-80 table produces `has_partner=NO` across the board; this is a structural
   consequence of the criterion, not "no homology".**
   Bidirectional ≥0.80 coverage is a reasonable definition of "same family" for short elements, but
   when the gold entries have a median on the order of 4 kb, it is **physically impossible** for a
   757 bp fragment to cover 80% of one. So the truncated entries are precisely the ones this threshold
   discards and writes as NO.
   That table measures "is there a corresponding family", while `gold_cov` / `max_gold_cov` measure
   "how much is covered"; the two must be cited separately. (§4 item 4 of the SINE README already gave
   the warning "no corresponding family ≠ no homology" for SINEs; on LINEs it becomes the dominant
   issue.)
   Measured in zebrafish, 994/1543 entries have a corresponding family under tier-80.

4. **`cov_best` can be stitched together from multiple HSPs**. When a fragment contains internal
   multiple copies, the same fragment aligns repeatedly to the same gold entry and the stitched
   coverage length exceeds the fragment's own length. `gold_side_table.py` counts and warns about
   these (19 (gold, fragment) pairs exceed 1.10× in zebrafish). Exclude them when citing `cov_best`.

5. **PLE and Retroposon are not included** (they are separate classes in this system). This matches
   the SINE convention, but bear in mind that PLE (Penelope), like LINE, is a non-LTR retrotransposon
   and shares the RT domain; folding them in later would require explicitly changing `TARGET_CLASS`
   and re-arguing the criteria.

6. **★ The Satellite convention difference between tier-80 and evalC applies to the LINE version too**
   (inherited from §4 item 11 of the SINE README): evalC's `WHITELIST` does not include `Satellite`
   and discards outright any pair whose gold class is Satellite, whereas this pipeline **does not**.
   This must be declared whenever tier-80 numbers are cited alongside the existing benchmark in the
   manuscript.

7. **Two column names that are easy to confuse; check the convention before citing**:
   - `n_gold_line_hits` counts **(query, gold) pairs**, not HSPs (multiple HSPs against the same gold
     entry have already been merged at the pair level);
   - `gold_len_ratio` in `coverage.tsv` is written as `0.000` for rows with no hit, whereas
     `median_len_ratio` in `gold_cov_dist.tsv` takes the median only over the subset with hits and
     non-zero `gold_len` — **same name, different conventions**.

8. **★ Ties in `gold_len` / `gold_best_line` are far more common than one would expect** (two
   gold-standard LINEs covered to exactly the same degree).
   Measured proportions of `gold_cov_tie=YES`: **Arabidopsis 119/213 = 55.9%**,
   **zebrafish 144/1543 = 9.3%**, rice 2/486, maize 0, fruit fly 0.
   Following the precedent of `dominant_class`, this has been made explicit: **take the largest
   `gold_len`; if still tied, take the lexicographically smallest `gold_id`, so that nothing depends
   on m6 line order**, with a `gold_cov_tie` column added to expose the ties.
   Before the fix, `gold_len` / `gold_len_ratio` for these rows took whichever appeared first in the
   m6 — **non-deterministic** — the very same pitfall as §4 item 12 of the SINE README.
   ★ Ties **do not affect the bucketing**: `E_truncated` looks only at `max_gold_cov`, and all tied
   candidates have the same value for it; measured, the per-bucket counts of all five species are
   identical item by item before and after the rule was added (zebrafish EDTA is still A 46 / E 181,
   RM2 A 45 / E 200).
   ★ That over half the Arabidopsis entries tie is itself another symptom of a copy-level gold
   standard: large numbers of near-identical copies of the same family are hit by the same query at
   exactly the same coverage (usually 1.000); see pitfall 1.

9. **All twelve limitations in §4 of the `2_check_SINE` README are inherited** (the summing convention,
   Repbase/Dfam not being independent controls, blastn deleting X characters, the tie rule); they are
   not repeated here — read that document before starting.
   ★ Especially `4_SINE_multispecies/CORRECTION_control_library_independence_20260815.md`:
   **there is no completely clean external yardstick**, so the narrative has to be a "health check",
   not a "scoring". The same applies to this LINE round — Repbase in zebrafish is a self-hit identity
   (all 393 entries at 1.000) and can serve only as a scale marker.

---

## 5. To do

- [ ] Figures (if they are to go into the manuscript: one for the length ratio, one for the gold-side
      full-length recovery rate; two are enough)
- [ ] The HiTE per-module attribution (`6_summary/hite_by_module.tsv` has been produced) has not been
      interpreted yet; the finding of the SINE round was that all the mislabelling came out of the TIR
      module, and whether the LINE round can likewise be pinned to a module is worth a look
- [ ] The low hit rate of those 659 maize Repbase entries is caused by a thin reference set; drawing
      conclusions from maize would require a different gold standard
- [ ] Whether to fold in PLE / Retroposon (see pitfall 5) is undecided

---

## 6. Directory

```
5_check_LINE/
├── README.md              this file
├── 0_bin/
│   ├── extract_line.py           extract sequences whose class is strictly LINE from the merged library
│   ├── run_blastn.sh             parameterized bidirectional blastn (algorithmic parameters character-for-character identical to the SINE version)
│   ├── check_blastn_params.sh    automatic verification of the sentence above
│   ├── classify_line.py          ★ core: the two sets of criteria side by side (bucket_strict / bucket_gold)
│   ├── gold_side_table.py        reverse m6 -> coverage table with one row per gold-standard LINE
│   ├── verify_line.py            independent verification (recomputed via a different implementation path)
│   ├── run_species.sh            five-step driver for a single species
│   ├── run_all.sh                batch run over species.tsv
│   ├── species.tsv               species / directory / merged library / gold standard / notes
│   └── summarize.py              cross-species summary
├── 1_Arabidopsis/  0_extract/ 1_blastn/ 2_classify/ 3_gold_side/ 4_verify/ run.log
├── 2_Rice/         same as above
├── 3_Zebrafish/    same as above (deepest reference set, the main conclusions rest on it)
├── 4_Corn/         same as above (thin_gold)
├── 5_Fruitfly/     same as above (thin_gold)
└── 6_summary/
    ├── summary_by_species.tsv    main table, 25 rows = 5 species x 5 sources
    ├── buckets_by_species.tsv    per-species bucket counts concatenated (both strict and gold)
    └── hite_by_module.tsv        HiTE bucket counts split by producing module
```

`2_classify/` holds five tables per species:
`coverage.tsv` (per entry; contains the two bucket columns `bucket_strict` / `bucket_gold`,
the six gold-side columns `gold_best_line` / `gold_len` / `max_gold_cov` / `gold_len_ratio` /
`n_gold_line_hits` / `gold_cov_tie`, and 10 `bp_<class>` columns),
`buckets.tsv` (both summaries, with the per-bucket entry count `n_<bucket>` **and the per-bucket base
count `bp_<bucket>`**, the latter aligned with the SINE version so that the "base-fate decomposition"
can be reproduced directly),
`gold_cov_dist.tsv` (the basis for the cutoff calibration), `bm_rlb_tier80.tsv` (same convention as
evalC), `threshold_sensitivity.tsv` (two sensitivity blocks: three levels of `strict_line_frac` +
three levels of `gold_cov`).
`3_gold_side/` holds two: `gold_side.tsv` (one row per gold-standard LINE, 25 columns) and
`gold_side_summary.tsv` (one row per source, 14 columns, including the `n_full_shortgold` column that
quantifies the inflation).

Pre-change versions: `0_bin/classify_line.py.bak_20260815`, `0_bin/gold_side_table.py.bak_20260815`.

Three conventions for reading the tables (inherited from the SINE version):
for rows with `evaluable=NO`, every column that depends on the gold standard is `NA` (**not 0**);
`n_line_seqs=0` means that tool took part in the merged library but output not a single LINE
(**a genuine 0**);
`small_sample=YES` means n < 20, not enough to support a claim on its own.
★ A fourth is added in this directory: for species with `gold_side_usable=NO` (Arabidopsis), the three
columns `med_max_gold_cov` / `med_gold_len_ratio` / `frac_E_truncated` **must not be cited**.

---

## 7. Revision log, 2026-08-15 (fixes made after the independent verification agent raised them)

The subagent that wrote the verification script raised 11 objections while reading
`classify_line.py`, of which 4 were genuine gaps and have been fixed:

| # | Gap | Fix | Effect on the results |
|---|---|---|---|
| 1 | Rows whose `source` is not among the five source names could get into `coverage.tsv` but were **silently dropped** by `buckets.tsv` / `gold_cov_dist.tsv` / `threshold_sensitivity.tsv`, so all three tables could come up short by an unexplained number of entries | print a warning when detected, stating how many are missing and pointing at the header prefix to check | measured 0 entries in all five species, so **no change to the numbers**; what was fixed is the fact that it had only been working by luck |
| 2 | The guard only blocked "0 gold-standard LINEs"; it did not block "an empty query set, so the m6 does not exist". The latter raises `FileNotFoundError`, which `run_species.sh` then logs as "the gold standard has no LINEs" — **the log text does not match the real cause** | distinguish the two cases at the start, each with its own message | the query set is non-empty in all five species; never triggered |
| 3 | **`gold_side()` used a strict `>` for `gcov > max_cov`, so when coverages tie, `gold_len` / `gold_best_line` follow m6 line order** — the very same pitfall as §4 item 12 of the SINE README | explicit rule: take the largest `gold_len`; if still tied, the lexicographically smallest `gold_id`; new `gold_cov_tie` column | **ties are more common than expected**: Arabidopsis 55.9%, zebrafish 9.3%. Per-bucket counts are **unchanged item by item** (only the determinacy of the three `gold_len` columns is affected); Arabidopsis `med_gold_len_ratio` changed accordingly (RM2 3.837→3.505, HiTE 1.883→1.696), and every number in this document is already the post-fix value |
| 4 | `buckets.tsv` had lost the per-bucket base counts (the SINE version has `bp_<bucket>`, the raw material for the "base-fate decomposition" table) | add the six `bp_<bucket>` columns | a column addition; existing numbers unchanged |

Three further points were adopted as documentation (the Satellite convention difference of pitfall 6,
the confusable column names of pitfall 7, and hard-writing "Arabidopsis's `bucket_gold`/E bucket are
unusable" into the `classify_line.py` docstring), and 2 were left untouched following the SINE
precedent (fragments whose `cov_best` is stitched from multiple HSPs are **not excluded from
"full-length recovery"**, since excluding them would break comparability with `gcov` in tier-80;
and "full-length recovery" stays at the single 0.80 level, which has the same origin as `MIN_COV` in
tier-80), while 1 shares a flaw with the SINE version but is not being fixed (`qlen=0` would divide by
zero, but the merged library contains no empty-sequence entries, and fixing it would make this version
inconsistent with the SINE one).

**After the fixes the whole pipeline was rerun; `verify_line.py` still reports 0 failed checks in all
five species, and the per-bucket counts are identical item by item before and after.**
Also: after the first run, the whole thing was rerun once **without any script having been changed**
(including rebuilding the blastn database), and `coverage.tsv` and `gold_side.tsv` came out
**byte-identical by md5** — the pipeline is deterministic and reproducible.
