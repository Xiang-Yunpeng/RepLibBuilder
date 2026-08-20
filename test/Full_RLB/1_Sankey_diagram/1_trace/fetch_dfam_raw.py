#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Extract the raw Dfam labels (the Type/SubType before normalization) for the five species.

The raw Dfam labels do not exist on disk: once RLB finishes it deletes the intermediate
EMBL files and keeps only the normalized clean.fa. Here we re-extract them with famdb
under exactly the same convention RLB uses, pulling metadata only, no sequences.

The convention must match run_evaluate.sh:
  --dfam_curation all  ->  famdb gets neither -c nor -u
  -ad both flags are required; drop either one and the entry count changes

Output: dfam_raw_labels.tsv  (species, seq_id, raw_label, kept_in_clean)
"""

import os
import re
import subprocess
import sys

RLB = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder"
FAMDB = os.path.join(RLB, "modules/famdb/famdb.py")
DFAM = "/data02/xiangyunpeng/Database/Dfam"
BASE = "/data02/xiangyunpeng/Project/Biotools/RepLib_Builder.bak_20260702/test"
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dfam_raw_labels.tsv")

SPECIES = [
    ("Arabidopsis", 3702),
    ("Rice", 4530),
    ("Corn", 4577),
    ("Fruitfly", 7227),
    ("Zebrafish", 7955),
]

RE_TYPE = re.compile(r"^CC\s+Type:\s*(.*)")
RE_SUBTYPE = re.compile(r"^CC\s+SubType:\s*(.*)")


def fetch_embl_meta(taxid):
    cmd = [sys.executable, FAMDB, "-i", DFAM, "families",
           "-f", "embl_meta", "-ad", str(taxid)]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"famdb failed for taxid={taxid}: {r.stderr[:500]}")
    return r.stdout


def parse_records(text):
    """Split records on //, taking (rm_id, raw_label) from each. Field for field this
    is equivalent to dfam_fetcher.py."""
    out = []
    rm_id = rm_type = rm_subtype = None
    for line in text.splitlines():
        if line.startswith("//"):
            if rm_id:
                raw = f"{rm_type}/{rm_subtype}" if rm_subtype else (rm_type or "")
                out.append((rm_id, raw))
            rm_id = rm_type = rm_subtype = None
            continue
        if line.startswith("ID "):
            rm_id = line.split()[1].strip(";")
        elif rm_type is None and RE_TYPE.match(line):
            rm_type = RE_TYPE.match(line).group(1).strip()
        elif rm_subtype is None and RE_SUBTYPE.match(line):
            rm_subtype = RE_SUBTYPE.match(line).group(1).strip()
    if rm_id:
        raw = f"{rm_type}/{rm_subtype}" if rm_subtype else (rm_type or "")
        out.append((rm_id, raw))
    return out


def read_clean_ids(species, taxid):
    """Read the clean.fa RLB actually produced to get the set of Dfam sequence IDs
    that were finally kept."""
    p = (f"{BASE}/Full_RLB/{species}/1_RLB/step1/step1_result"
         f"/01.public_db/Dfam/Dfam_taxID_{taxid}_clean.fa")
    ids = []
    with open(p) as fh:
        for line in fh:
            if line.startswith(">"):
                ids.append(line[1:].split()[0].split("#", 1)[0])
    return ids


rows = []
for sp, taxid in SPECIES:
    recs = parse_records(fetch_embl_meta(taxid))
    kept = set(read_clean_ids(sp, taxid))
    n_kept = 0
    for rm_id, raw in recs:
        sid = "Dfam_" + rm_id
        in_clean = sid in kept
        n_kept += in_clean
        rows.append((sp, sid, raw, "1" if in_clean else "0"))
    print(f"{sp:<12} taxid {taxid:<6} parsed {len(recs):>5} entries  "
          f"of which {n_kept:>5} entered clean.fa  (clean.fa actually holds {len(kept)})")
    if n_kept != len(kept):
        print(f"  Error: does not match the clean.fa entry count, off by {len(kept) - n_kept}")

with open(OUT, "w") as fh:
    fh.write("species\tseq_id\traw_label\tkept_in_clean\n")
    for r in rows:
        fh.write("\t".join(r) + "\n")

print(f"\nOutput: {OUT}  {len(rows)} rows in total")
