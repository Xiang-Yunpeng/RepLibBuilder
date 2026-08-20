#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build the per-sequence provenance table: the before/after identity of every
sequence that passes through RLB.

Emits one long table, one row per sequence:
  species  source  seq_id  raw_label  norm_label  diag_tag  in_final

raw_label  = the original label written by each source tool/database (before normalization)
norm_label = the canonical Dfam label after RLB normalization
diag_tag   = one of the five diagnostic tags; only the three de novo sources carry one
in_final   = whether the sequence survives into the final library after step2 redundancy removal

Tracing relies entirely on sequence IDs staying unchanged across processing. The one
exception is Repbase: after merging there are entries sharing a name, which RLB
disambiguates with a _dupN suffix, so Repbase is aligned positionally by input order
rather than looked up by ID.

Dependencies: standard library only. Run fetch_dfam_raw.py first to generate
dfam_raw_labels.tsv.
"""

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test"
DFAM_TSV = os.path.join(HERE, "dfam_raw_labels.tsv")
OUT = os.path.join(HERE, "trace_table.tsv")

SOURCES = ["Repbase", "Dfam", "HiTE", "EDTA", "RM2"]
DENOVO = {"HiTE", "EDTA", "RM2"}
DIAG = {"Confirmed", "Corrected", "Recovered", "Exempted", "Unverified"}

# directory name, Latin name, Repbase file suffix, EDTA output file name
SPECIES = [
    ("Arabidopsis", "Arabidopsis_thaliana", "arabidopsis",
     "Arabidopsis_thaliana.fa.mod.EDTA.TElib.fa"),
    ("Rice", "Oryza_sativa", "rice",
     "Oryza_sativa.fa.mod.EDTA.TElib.fa"),
    ("Corn", "Zea_mays", "corn",
     "Zea_mays_normalized.fa.mod.EDTA.TElib.fa"),
    ("Fruitfly", "Drosophila_melanogaster", "fruitfly",
     "Drosophila_melanogaster.fa.mod.EDTA.TElib.fa"),
    ("Zebrafish", "Danio_rerio", "zebrafish",
     "Danio_rerio_normalized.fa.mod.EDTA.TElib.fa"),
]


def headers(path):
    """Yield fasta headers one by one (with the > and trailing whitespace stripped)."""
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                yield line[1:].rstrip("\n").rstrip()


def parse_repbase_input(path):
    """A raw Repbase header is three tab-separated columns: sequence name / raw label / species.
    Returns [(core_id, raw_label), ...] in file order."""
    out = []
    for h in headers(path):
        parts = h.split("\t")
        if len(parts) < 2:
            raise ValueError(f"Repbase header is not three tab-separated columns: {h!r}")
        out.append((parts[0].strip(), parts[1].strip()))
    return out


def parse_denovo_input(path):
    """HiTE/EDTA/RM2: take the first whitespace token, then split on the first #.
    This matches how RLB's normalizer.py reads them, so the bracketed tail on RM2
    entries falls off naturally. HiTE has entries with no # at all; their raw_label
    is recorded as an empty string."""
    out = {}
    for h in headers(path):
        tok = h.split()[0] if h.split() else ""
        sid, sep, label = tok.partition("#")
        if sid in out:
            raise ValueError(f"duplicate sequence ID within the input file: {sid} in {path}")
        out[sid] = label if sep else ""
    return out


def apply_dupn(core_ids):
    """Reproduce RepbaseFixer._apply_dedup: the Nth occurrence of a shared name
    becomes <id>_dupN."""
    seen = {}
    out = []
    for cid in core_ids:
        seen[cid] = seen.get(cid, 0) + 1
        out.append(cid if seen[cid] == 1 else f"{cid}_dup{seen[cid]}")
    return out


def parse_merged(path):
    """Merged-library header: >SOURCE[_DIAGTAG]_originalID#canonicalLabel[ description tail]
    Returns [(source, diag_tag, seq_id, norm_label), ...] in file order.
    seq_id keeps the complete original ID that follows the SOURCE_ prefix
    (including _dupN for Repbase)."""
    out = []
    for h in headers(path):
        tok = h.split()[0] if h.split() else ""
        sid, sep, norm = tok.partition("#")
        if not sep:
            raise ValueError(f"merged-library header has no #: {h!r}")
        src = None
        for s in SOURCES:
            if sid.startswith(s + "_"):
                src = s
                rest = sid[len(s) + 1:]
                break
        if src is None:
            raise ValueError(f"cannot identify the source of this merged-library header: {h!r}")
        if src in DENOVO:
            tag, _, oid = rest.partition("_")
            if tag not in DIAG:
                raise ValueError(f"unrecognized diagnostic tag {tag!r}: {h!r}")
        else:
            tag, oid = "", rest
        out.append((src, tag, oid, norm))
    return out


def read_dfam_raw():
    """Read the output of fetch_dfam_raw.py, keyed by (species, Dfam ID without prefix)."""
    if not os.path.exists(DFAM_TSV):
        sys.exit(f"Error: {DFAM_TSV} is missing; run fetch_dfam_raw.py first")
    d = {}
    with open(DFAM_TSV) as fh:
        next(fh)
        for line in fh:
            sp, sid, raw, _kept = line.rstrip("\n").split("\t")
            d[(sp, sid[len("Dfam_"):])] = raw
    return d


dfam_raw = read_dfam_raw()
rows = []
report = []

for sp, latin, rb_low, edta_name in SPECIES:
    root = f"{BASE}/Full_RLB/{sp}/1_RLB"
    merged = parse_merged(f"{root}/step1/step1_result/03.merge_db/step1_combined_raw.fa")

    final_ids = set()
    for h in headers(f"{root}/step2/step2_result/02.cluster/step2_clustered_final.fa"):
        tok = h.split()[0] if h.split() else ""
        final_ids.add(tok.partition("#")[0])

    rb_in = parse_repbase_input(
        f"{root}/step1/step1_sh/Repbase_{rb_low}.fa")
    rb_expect = apply_dupn([c for c, _ in rb_in])
    rb_labels = dict(zip(rb_expect, [lab for _, lab in rb_in]))

    denovo_in = {
        "HiTE": parse_denovo_input(
            f"{BASE}/Model_Organism/{latin}/3_HiTE_mask/1_HiTE/HiTE_result/all_TE.fa"),
        "EDTA": parse_denovo_input(
            f"{BASE}/Model_Organism/{latin}/4_EDTA_mask/1_EDTA/EDTA_result/{edta_name}"),
        "RM2": parse_denovo_input(
            f"{BASE}/Model_Organism/{latin}/5_RM2_mask/1_RM2/1_build_db"
            f"/build_db_result/{latin}_db-families.fa"),
    }

    # Repbase is aligned positionally: the Repbase block in the merged library must
    # follow exactly the same order as the input file
    rb_merged = [r for r in merged if r[0] == "Repbase"]
    if [r[2] for r in rb_merged] != rb_expect:
        sys.exit(f"Error: {sp} Repbase positional alignment failed, "
                 f"merged library has {len(rb_merged)} entries vs {len(rb_expect)} expected from the input")

    n_miss = 0
    for src, tag, oid, norm in merged:
        if src == "Repbase":
            raw = rb_labels[oid]
        elif src == "Dfam":
            raw = dfam_raw.get((sp, oid))
            if raw is None:
                n_miss += 1
                raw = ""
        else:
            raw = denovo_in[src].get(oid)
            if raw is None:
                n_miss += 1
                raw = ""
        sid = f"{src}_{tag}_{oid}" if tag else f"{src}_{oid}"
        rows.append((sp, src, sid, raw, norm, tag,
                     "1" if sid in final_ids else "0"))

    n_final = sum(1 for r in rows[-len(merged):] if r[6] == "1")
    report.append((sp, len(merged), n_final, len(final_ids), n_miss))
    print(f"{sp:<12} merged library {len(merged):>6} entries  into final library {n_final:>6} entries  "
          f"(final library actually holds {len(final_ids):>6})  raw labels missing {n_miss}")

with open(OUT, "w") as fh:
    fh.write("species\tsource\tseq_id\traw_label\tnorm_label\tdiag_tag\tin_final\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

print(f"\nOutput: {OUT}  {len(rows)} rows in total")

bad = [r for r in report if r[2] != r[3] or r[4] != 0]
if bad:
    print("\nWarning: the following species do not reconcile")
    for sp, nm, nf, nfa, nmiss in bad:
        print(f"  {sp}: marked as entering the final library {nf} vs final library actually holds {nfa}, raw labels missing {nmiss}")
    sys.exit(1)
print("Reconciliation passed: final-library entry counts agree for all five species, zero missing raw labels")
