# Full_RLB — five-source RLB integration across five species

`/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test/Full_RLB/`

★ **Resume entry point = the working-progress notes (not distributed here)** (created 2026-08-16; it covers three
blocks — the main figure (G) revision, the five-species LINE analysis `5_check_LINE/`, and the LINE
companion figure `6_plot_LINE/` — including the open decisions and the rulings already locked in).

Five-source integration results feeding the manuscript's "namespace convergence" main figure.
**The numbers never mix with those of the `Model_Organism/` benchmark tree**, but this line reads its
inputs from `Model_Organism/` and cannot be run without it: the three de novo sources of all five
`run_evaluate.sh`, the raw labels at the left end of the Sankey diagram, and every gold standard used by
the SINE and LINE lines are all taken from `Model_Organism/`; the reverse dependency is nil.
Every benchmarking number still comes from `Model_Organism/Work/2_eval/` — do not mix the two.

- Five sources = Repbase + Dfam + HiTE + EDTA + RM2
- Five species directories = `Arabidopsis` / `Rice` / `Corn` / `Fruitfly` / `Zebrafish` (English common names, decided by the user on 2026-08-13)
- Software used = `/data02/xiangyunpeng/Project/Biotools/RepLib_Builder/` (git clone, v1.0.2)

---

## 1. Current status (2026-08-14)

**step1 + step2 finished for all five species, exit code 0 throughout, all five sources present.**

| Species | Repbase | Dfam | HiTE | EDTA | RM2 | Merged library | Final library | Redundancy loss |
|---|---|---|---|---|---|---|---|---|
| Arabidopsis | 1,240 | 409 | 562 | 897 | 593 | 3,701 | 2,622 | 29.2% |
| Rice | 3,692 | 1,774 | 3,070 | 9,652 | 1,933 | 20,121 | 15,044 | 25.2% |
| Corn | 6,660 | 721 | 5,861 | 19,181 | 1,896 | 34,319 | 27,890 | 18.7% |
| Fruitfly | 395 | 958 | 279 | 600 | 367 | 2,599 | 1,722 | 33.7% |
| Zebrafish | 2,641 | 1,960 | 4,029 | 8,031 | 2,666 | 19,327 | 12,420 | 35.7% |

The per-source counts sum to the merged-library entry count; this checks out for all five species.

Source composition of the final library:

| Species | Largest source | Remainder |
|---|---|---|
| Arabidopsis | Repbase 992 | EDTA 679 / RM2 355 / Dfam 354 / HiTE 242 |
| Rice | EDTA 8,440 | Repbase 2,677 / HiTE 1,595 / Dfam 1,373 / RM2 959 |
| Corn | EDTA 17,128 | Repbase 5,410 / HiTE 3,839 / RM2 996 / Dfam 517 |
| Fruitfly | **Dfam 624** | EDTA 537 / RM2 238 / Repbase 188 / HiTE 135 |
| Zebrafish | EDTA 7,080 | HiTE 1,918 / Repbase 1,816 / RM2 1,394 / Dfam 212 |

★ Fruit fly is the only species in which Dfam ranks first; in the other four EDTA leads.

Runtime (`-t 8`, night of 2026-08-13): step1, five species in parallel, about 2 minutes; step2, maize
**1h37m** on the critical path, the rest 8–13 minutes. The step2 bottleneck is CD-HIT, which scales
non-linearly with library size.

---

## 2. Why the 2026-08-13 rerun happened (important)

**A three-species run (Rice/Corn/Zebrafish) was carried out on 2026-08-12; those results are void.**

Reason: at that time the three de novo sources were fed from
`Model_Organism/<species>/TE_lib/{HiTE,EDTA,RM2}/*.normalized.fa`,
and the trailing `.normalized.fa` suffix on those files means **the labels had already been pre-normalized
by the external script `normalize_te_classif.py`**. Drawing the Sankey diagram from them puts labels that
have already been through one round of convergence at the left end, which distorts the figure
(measured: about 93% of the rice EDTA headers had been rewritten: `DNA/DTT`→`DNA/TcMar`, `#unknown`→`#Unknown/Unknown`).

The correct input is each tool's **raw output**:

```
HiTE:  Model_Organism/<latin_name>/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa
EDTA:  Model_Organism/<latin_name>/4_EDTA_mask/1_EDTA/EDTA_result/<X>.fa.mod.EDTA.TElib.fa
RM2:   Model_Organism/<latin_name>/5_RM2_mask/1_RM2/1_build_db/build_db_result/<latin_name>_db-families.fa
```

**★ Naming trap**: the `_normalized` inside EDTA's output filenames is part of the **genome filename**, not
a sign that the labels were normalized.
`Zea_mays_normalized.fa.mod.EDTA.TElib.fa` is the **right** one (raw output);
`Zea_mays_normalized.fa.mod.EDTA.TElib.normalized.fa` (with the extra layer at the end) is the one that **must not be used**.

**★ RM2 trap**: `5_RM2_mask/1_RM2/2_run_RM2/run_RM2_result/RM_*/LTR_*/families.fa` is also called families.fa,
but it is an intermediate product of the LTR sub-step (rice: only 454 entries vs 1,933 in the real thing). Use `1_build_db/build_db_result/`.

Effect of the rerun on the results: **not a single entry count changed; only the labels did**. The step2
final-library counts and source composition are therefore identical to the old run
(rice 15044, maize 27890, zebrafish 12420, item for item),
but **the step1 diagnostic-tag statistics changed**, with EDTA's `Exempted` shooting up:

| Species | EDTA Exempted, old run | New run |
|---|---|---|
| Rice | 0 | 1,638 |
| Corn | 0 | 2,085 |
| Zebrafish | 14 | 1,358 |

The cause is that the old pre-normalization had rewritten EDTA's proprietary codes into Dfam-canonical
labels, so RLB's exemption logic no longer recognized those structural classes.
**All five-tag statistics from the old run are void; use this run's.**

The old results are archived under `1_RLB/step{1,2}/step{1,2}_result.bak_20260813` for
**the three species Rice / Corn / Zebrafish**
(★ Arabidopsis and fruit fly were never run on 8-12, so there is nothing archived — this is not an omission).
There is also a directory-level backup, `Full_RLB.bak_20260813` (`cp -a`):
- `du -sb` gives **1,136,174,428** bytes on both sides
- `find | wc -l` gives **218** on both sides (★ this count includes directories; counting files only, `find -type f | wc -l` gives **153** — do not mix them up)
- ★ That backup is a snapshot as of 8-13: it **contains only the three species Rice/Corn/Zebrafish plus an empty 1_Sankey_diagram**,
  and none of the later additions — Arabidopsis / Fruitfly / 0_check / README.md

---

## 3. Directory layout and reproduction

```
Full_RLB/
├── 0_check/
│   ├── check_dfam.sh      before the run: verify that the Dfam partitions for all five species are in place
│   └── check_result.sh    after the run: check the per-source counts and the final library's source composition
├── <species>/1_RLB/step1/step1_sh/{Repbase_cat.sh, run_evaluate.sh, Repbase_<lowercase>.fa}
│                    step1_result/{01.public_db, 02.denovo_db, 03.merge_db, 04.report}
│                    step2/step2_sh/run_build.sh
│                    step2_result/{01.filter, 02.cluster}
├── <species>/2_mask/       empty, RepeatMasker masking not yet run (★ only Rice/Corn/Zebrafish have this
│                           directory; for Arabidopsis and fruit fly it was never even created)
└── 1_Sankey_diagram/      namespace-convergence Sankey diagram; see its own README
```

```bash
source /home/xiangyunpeng/anaconda3/etc/profile.d/conda.sh && conda activate repeat
cd .../Full_RLB

bash 0_check/check_dfam.sh                              # verify first, see section 4
bash <species>/1_RLB/step1/step1_sh/Repbase_cat.sh      # seconds; includes its own entry-count check
bash <species>/1_RLB/step1/step1_sh/run_evaluate.sh     # 1-2 minutes
bash <species>/1_RLB/step2/step2_sh/run_build.sh        # see the runtimes above
bash 0_check/check_result.sh
```

Both `run_evaluate.sh` and `run_build.sh` carry a guard: **a non-empty output directory aborts with an
error**, and nothing is ever deleted automatically. To rerun, clear or rename the old `step*_result` yourself.

Shared parameters: `--dfam_curation all`, `-t 8`, and for step2 `--dedup_unknown -c 0.8 -aL 0.8 -aS 0.8`.
TEsorter libraries: `rexdb-plant` for the three plants, `rexdb-metazoa` for the two animals.

---

## 4. Dfam partitions (★ a pitfall already hit; read before any rerun)

When a partition is missing, famdb **raises no error and simply returns fewer families**. RLB then finishes
normally with exit code 0 and produces a bogus "five-source" library.

| Species | taxid | Partition | Partition clade |
|---|---|---|---|
| Arabidopsis | 3702 | **5** | rosids |
| Rice | 4530 | 6 | Viridiplantae |
| Corn | 4577 | 6 | Viridiplantae |
| Fruitfly | 7227 | **1** | Brachycera |
| Zebrafish | 7955 | 4 | Otomorpha |

Partitions 1 and 5 were downloaded and added ad hoc by the user on 2026-08-13 (they had been `[ Absent ]`,
and the lineage-specific counts for both Arabidopsis and fruit fly were 0). After adding them:
Arabidopsis 503 / fruit fly 608, verification passed.

**★ Do not assume Arabidopsis shares partition 6 with rice and maize.** The official description of
partition 6 explicitly removes the rosids and lists them separately as partition 5, and Arabidopsis is a
Brassicaceae = rosid.

**★ Two verification criteria**:
1. `famdb.py ... info` — check that the target partition is not `[ Absent ]`
2. `famdb.py ... lineage -ad -f totals <taxid>` — the **lineage-specific count must be far greater than 0**
   (★ **do not add `-c`**: curated is permanently 0 for rice and maize; ★ **do not go by the `found in partitions` field**,
   which proved unreliable — rice partition 6 was demonstrably present and yielded 1905 entries, yet the
   field still reported `partitions: 0`)

To find out which partition a given taxid belongs to, the cleanest command is `famdb.py ... names <taxid>`,
which prints `Partition: N` directly.

`lineage -f totals` prints two numbers (ancestors / lineage-specific), and **what RLB actually extracts is
their sum**: rice 9+1905=1914, maize 9+1628=1637, zebrafish 249+1717=1966, Arabidopsis 9+503=512, fruit fly 392+608=1000.

---

## 5. Repbase merge convention (settled)

RLB's `--repbase` accepts only one file, so the main library and the appendix are `cat`-ed together on the spot.

| Species | Main library | appendix | Total | Species specificity |
|---|---|---|---|---|
| Arabidopsis | athrep.ref 1136 | athapp.ref 104 | 1,240 | **100%** |
| Rice | oryrep.ref 3464 | oryapp.ref 228 | 3,692 | 99.3% (remainder from close relatives in *Oryza*) |
| Corn | grasrep.ref 6510 | grasapp.ref 150 | 6,660 | **Zea mays only 32.9%** |
| Fruitfly | drorep.ref 327 | droapp.ref 68 | 395 | 92.7% |
| Zebrafish | zebrep.ref 2473 | zebapp.ref 168 | 2,641 | **100%** |

- **There is no Zea-specific Repbase library**, so the whole grass-family set has to be used (mixing in
  wheat 1808, sorghum 1007, sugarcane 360 and others). This sits uneasily with the manuscript's framing of
  a "species-specific TE library", and a reviewer may well raise it.
- Of the 395 fruit fly entries, 29 come from congeneric *Drosophila* species; the user's decision is
  **not to filter them**, consistent with the maize convention.
- ★ All appendix files live in the `RepBase30.07.fasta/appendix/` subdirectory; a top-level `ls` will not show `grasapp.ref`.
- ★ `angrep.ref` holds **Anopheles (mosquitoes)**, not angiosperms. Checked: all 884 entries are *Anopheles*.
- After the Repbase `cat` there are **duplicate entry names** (567 across the five species); RLB resolves them
  with a `_dupN` suffix, so IDs are globally unique inside the merged library.

---

## 6. Known loose ends

- [ ] `2_mask/` is empty everywhere; RepeatMasker masking has not been run (not needed for the main figure,
      but needed for the benchmark evaluation); and only Rice/Corn/Zebrafish even have the directory
- [ ] Maize keeps only 721/1637 Dfam entries, because 56% of the entries fall in the Unknown top-level class
      and are discarded by default. Discard rates for the other species are all below 7%
      (Arabidopsis 103/512, rice 140/1914, fruit fly 42/1000, zebrafish 6/1966).
      Whether to rerun maize alone with `--dfam_keep_unknown` is **undecided**.
- [ ] One comment in `te_mapping_rules.tsv` contradicts the implementation (the result is correct; only the
      comment is wrong): the comment says HiTE's `DNA/MULE` is rolled up to `DNA/MULE-MuDR`, whereas the rule
      actually maps it to `DNA/MULE`.
