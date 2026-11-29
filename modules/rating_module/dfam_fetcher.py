import os
import json
from contextlib import ExitStack
import sys
import re
import subprocess
from utils.common import ensure_dir
from .dfam_database import DfamDatabase
from .normalizer import format_te_label

class DfamFetcher:
    # famdb 'families' flags selecting which record set to export.
    CURATION_FLAGS = {"curated": " --curated", "uncurated": " --uncurated", "all": ""}

    # Below this many retained families, 'curated' mode is probed for a possibly
    # much larger uncurated pool and a warning is emitted (see _warn_if_sparse).
    SPARSE_THRESHOLD = 100

    def __init__(self, dfam_db, tax_id, build_rm_path, output_dir, te_dict,
                 curation="curated", keep_unknown=False, keep_tmp=False, database=None, diagnose_uncurated=False):
        """
        Args:
            dfam_db (str): Path to a directory of unpacked Dfam FamDB files.
            tax_id (str): NCBI Taxonomy ID.
            build_rm_path (str): [Obsolete] Maintained for argument compatibility only. Ignored.
            output_dir (str): Output directory.
            te_dict (TEDictionary): Pre-loaded TE dictionary used to normalize the
                                    Dfam Type/SubType labels through the same gate
                                    as every other source (identity mapping for
                                    canonical Dfam labels).
            curation (str): Which Dfam record set to export: 'curated' (DF and
                            auxiliary records, the default), 'uncurated'
                            (DR plus nine digits) or 'all', matching FamDB.
            keep_unknown (bool): Keep all exported families whose normalized
                                 class is Unknown, whether curated or uncurated,
                                 together with their derived buffers.
            keep_tmp (bool): Keep the intermediate EMBL export and the pre-filter
                             FASTA so that discarded families can be reviewed.
            diagnose_uncurated (bool): Split retained DR primary families for
                             diagnosis. The CLI enables this by default when
                             uncurated is included, unless explicitly skipped.
                             False preserves the standalone extraction API.
        """
        self.dfam_db = dfam_db
        self.tax_id = str(tax_id)
        self.te_dict = te_dict

        if curation not in self.CURATION_FLAGS:
            raise ValueError(
                f"Invalid Dfam curation mode: {curation!r} "
                f"(expected one of {', '.join(sorted(self.CURATION_FLAGS))})"
            )
        self.curation = curation
        self.keep_unknown = bool(keep_unknown)
        self.keep_tmp = bool(keep_tmp)
        self.diagnose_uncurated = bool(diagnose_uncurated)
        self.diagnostic_count = 0
        self.family_records = []
        self.derived_records = []
        self._seen_accessions = set()

        # Provenance counters, exposed through .stats for the Step 1 report.
        self.n_records = 0            # EMBL records successfully parsed
        self.n_written = 0            # families written to the output FASTA
        self.n_dropped = 0            # families dropped because their class is Unknown
        self.uncurated_available = None

        self.database = database if database is not None else DfamDatabase(dfam_db)
        self.required_partitions = self.database.validate_taxon(self.tax_id, self.curation)
        self.dfam_db = self.database.directory
        self.famdb_path = self.database.reader_path
        self.famdb_python = sys.executable
        self.output_dir = ensure_dir(output_dir)

        self.output_fasta = os.path.join(self.output_dir, f"Dfam_taxID_{self.tax_id}_clean.fa")
        self.temp_embl = os.path.join(self.output_dir, "temp_Dfam.embl")
        self.temp_raw_fa = os.path.join(self.output_dir, "temp_Dfam_raw.fa")
        self.diagnostic_fasta = os.path.join(self.output_dir, "Dfam_uncurated.fa")
        self.raw_buffers = os.path.join(self.output_dir, "Dfam_uncurated_buffers.fa")
        self.diagnosed_buffers = os.path.join(self.output_dir, "Dfam_diagnosed_buffers.fa")
        self.records_path = os.path.join(self.output_dir, "Dfam_records.json")

    def _embl_to_fasta(self, embl_file, fasta_file, raw_fasta_file=None):
        """
        100% Python port of RepeatMasker's buildRMLibFromEMBL.pl.
        Pixel-perfect output matching the original Perl script, with Dfam_ prefix added.

        Families whose normalized class is Unknown are filtered out here unless
        self.keep_unknown is set, for both curated and uncurated entries. When
        raw_fasta_file is given, every parsed family is additionally written there
        before filtering, so that the discarded records remain reviewable.
        """
        with ExitStack() as stack:
            f_raw = stack.enter_context(open(raw_fasta_file, 'w')) if raw_fasta_file else None
            f_diag = stack.enter_context(open(self.diagnostic_fasta, 'w')) if self.diagnose_uncurated else None
            f_buffers = stack.enter_context(open(self.raw_buffers, 'w')) if self.diagnose_uncurated else None
            self.__embl_to_fasta(embl_file, fasta_file, f_raw, f_diag, f_buffers)
        if self.diagnose_uncurated:
            self._write_records()

    def __embl_to_fasta(self, embl_file, fasta_file, f_raw, f_diag, f_buffers):
        with open(embl_file, 'r') as f_in, open(fasta_file, 'w') as f_out:
            record_lines = []

            def process_record(lines):
                if not lines: return
                
                rm_id = ""
                accession = ""
                family_name = ""
                rm_type = ""
                rm_subtype = ""
                rm_desc = ""
                rm_species_list = []
                rm_search_stages = []
                rm_buffer_stages = []
                seq_buffer = []
                in_sq = False
                
                for line in lines:
                    # Strip ONLY line breaks to preserve any structural leading/trailing spaces
                    line_str = line.strip('\r\n')
                    if not line_str: continue
                    
                    if in_sq:
                        # Only keep A-Z, a-z (removes spaces, block numbers, etc.)
                        clean_seq = re.sub(r'[^A-Za-z]', '', line_str)
                        seq_buffer.append(clean_seq)
                        continue
                        
                    if line_str.startswith('ID '):
                        parts = line_str.split()
                        if len(parts) > 1:
                            rm_id = parts[1].strip(';')
                    elif line_str.startswith('AC '):
                        if not accession:
                            accession = line_str[3:].strip().split(';')[0].strip()
                    elif line_str.startswith('NM '):
                        family_name = line_str[3:].strip()
                    elif line_str.startswith('DE '):
                        # Append multiple lines of descriptions perfectly
                        new_desc = line_str[3:].strip()
                        rm_desc = f"{rm_desc} {new_desc}" if rm_desc else new_desc
                    else:
                        m_type = re.match(r'^CC\s+Type:\s*(.*)', line_str)
                        if m_type:
                            rm_type = m_type.group(1).strip()
                            continue
                            
                        m_subtype = re.match(r'^CC\s+SubType:\s*(.*)', line_str)
                        if m_subtype:
                            rm_subtype = m_subtype.group(1).strip()
                            continue
                            
                        m_species = re.match(r'^CC\s+Species:\s*(.*)', line_str)
                        if m_species:
                            sp_raw = m_species.group(1).strip()
                            for sp in sp_raw.replace(';', ' ').split(','):
                                sp_clean = sp.strip()
                                if sp_clean: rm_species_list.append(sp_clean)
                            continue
                            
                        m_stages = re.match(r'^CC\s+SearchStages:\s*(.*)', line_str)
                        if m_stages:
                            st_raw = m_stages.group(1).strip()
                            for st in st_raw.split(','):
                                st_clean = st.strip()
                                if st_clean: rm_search_stages.append(st_clean)
                            continue
                            
                        m_buffer = re.match(r'^CC\s+BufferStages:\s*(.*)', line_str)
                        if m_buffer:
                            bs_raw = m_buffer.group(1).strip()
                            for bs in bs_raw.split(','):
                                bs_clean = bs.strip()
                                if bs_clean: rm_buffer_stages.append(bs_clean)
                            continue
                            
                        if line_str.startswith('SQ '):
                            in_sq = True
                
                if not rm_id:
                    return
                
                # 1. Normalize the Type/SubType through the dictionary so that
                #    the Dfam classification label passes through the same gate
                #    as every other source. For canonical Dfam labels this is an
                #    identity mapping, but it guarantees a uniform
                #    "Class/Superfamily" format across all libraries. The
                #    structural buffer records below are NOT TE class labels and
                #    are intentionally left untouched.
                raw_label = f"{rm_type}/{rm_subtype}" if rm_subtype else rm_type
                norm_class, norm_superfam = self.te_dict.normalize(
                    "Dfam", raw_label if raw_label else "Unknown"
                )
                te_label = format_te_label(norm_class, norm_superfam)
                type_str = f"#{te_label}"

                # 1b. Class-level Unknown gate. A family is discarded when its
                #     CLASS is Unknown -- that is "Unknown" or "Unknown/<subtype>".
                #     "<Class>/Unknown" is a known class with an undetermined
                #     superfamily and is always kept. This reproduces the criterion
                #     of the external awk filter this gate replaces, while also
                #     discarding the record's derived #buffer sequences instead of
                #     leaving them behind as orphans.
                accession = accession or rm_id
                # FamDB includes auxiliary accessions (e.g. tRNAs) in curated.
                curation = "uncurated" if re.fullmatch(r"DR[0-9]{9}", accession) else "curated"
                self.n_records += 1
                keep = self.keep_unknown or not te_label.startswith("Unknown")
                if keep:
                    self.n_written += 1
                else:
                    self.n_dropped += 1
                if self.diagnose_uncurated:
                    if accession in self._seen_accessions:
                        raise ValueError(f"Duplicate Dfam accession in EMBL export: {accession}")
                    self._seen_accessions.add(accession)
                diagnose = self.diagnose_uncurated and curation == "uncurated" and keep
                record = {
                    "accession": accession,
                    "name": family_name,
                    "source": "Dfam",
                    "curation": curation,
                    "original_class": raw_label or "Unknown",
                    "normalized_class": te_label,
                    "kept": keep,
                    "diagnosed": False,
                    "diagnostic_tag": None,
                    "final_class": te_label if keep else None,
                    "output_id": (None if diagnose else (rm_id if rm_id.startswith("Dfam_") else "Dfam_" + rm_id)) if keep else None,
                }
                if self.diagnose_uncurated:
                    self.family_records.append(record)
                if diagnose:
                    self.diagnostic_count += 1
                targets = [f_out] if keep and not diagnose else []
                if f_raw is not None:
                    targets.append(f_raw)
                if not targets and not diagnose:
                    return

                # 2. Recreate Perl's Species logic (Includes trailing space per item)
                species_str = ""
                for sp in rm_species_list:
                    species_str += f"@{sp} "
                    
                # 3. Recreate Perl's Search Stages string handling
                stage_str = "[S:"
                for st in rm_search_stages:
                    stage_str += f"{st},"
                stage_str += "]"
                stage_str = stage_str.replace(",]", "]")
                
                # 4. Retain original case (Do not force .upper() as Perl doesn't either)
                full_seq = "".join(seq_buffer)
                
                def write_fasta(header_id, h_type, h_species, h_stages, h_desc, sequence):
                    if diagnose:
                        if "#buffer" in h_type:
                            suffix = h_type.split("#", 1)[0].lstrip('_') or "full"
                            derived_id = f"{accession}_buffer_{suffix}"
                            f_buffers.write(f">{derived_id}#buffer\n")
                            for i in range(0, len(sequence), 50):
                                f_buffers.write(sequence[i:i+50] + "\n")
                            self.derived_records.append({
                                "input_id": derived_id,
                                "parent_accession": accession,
                                "curation": "uncurated",
                                "source": "Dfam",
                                "region": suffix,
                                "diagnostic_tag": None,
                                "output_id": None,
                            })
                        else:
                            f_diag.write(f">{accession}#{raw_label or 'Unknown'}\n")
                            for i in range(0, len(sequence), 50):
                                f_diag.write(sequence[i:i+50] + "\n")
                    # Ensure the ID starts with 'Dfam_'
                    if not header_id.startswith("Dfam_"):
                        header_id = f"Dfam_{header_id}"
                        
                    # Pixel-perfect Perl string interpolation recreation:
                    header_line = f">{header_id}{h_type} {h_species} {h_stages} {h_desc}"
                    for fh in targets:
                        fh.write(header_line + "\n")

                    # Wrap sequence at 50 base pairs
                    for i in range(0, len(sequence), 50):
                        for fh in targets:
                            fh.write(sequence[i:i+50] + "\n")
                
                # Write standard sequence
                write_fasta(rm_id, type_str, species_str, stage_str, rm_desc, full_seq)
                
                # Process and write buffer sequences
                stage_hash = {}
                for bs in rm_buffer_stages:
                    m_range = re.match(r'(\d+)\[(\d+)-(\d+)\]', bs)
                    if m_range:
                        stage, start, end = m_range.groups()
                        key = f"{start}-{end}"
                        if key not in stage_hash: stage_hash[key] = []
                        stage_hash[key].append(stage)
                    else:
                        m_full = re.match(r'(\d+)', bs)
                        if m_full:
                            stage = m_full.group(1)
                            key = "full"
                            if key not in stage_hash: stage_hash[key] = []
                            stage_hash[key].append(stage)
                
                for key, stages in stage_hash.items():
                    b_st_joined = ",".join(stages)
                    b_stages_str = f"[S:{b_st_joined}]"
                    
                    if key == "full":
                        b_type = "#buffer"
                        b_seq = full_seq
                    else:
                        start, end = map(int, key.split('-'))
                        b_type = f"_{start}_{end}#buffer"
                        # Translate Perl's 1-based index to Python's 0-based
                        b_seq = full_seq[start-1 : end]
                        
                    write_fasta(rm_id, b_type, species_str, b_stages_str, rm_desc, b_seq)

            for line in f_in:
                if line.strip() == '//':
                    process_record(record_lines)
                    record_lines = []
                else:
                    record_lines.append(line)
                    
            if record_lines:
                process_record(record_lines)

    def _write_records(self):
        with open(self.records_path, "w") as out:
            json.dump({"families": self.family_records, "derived": self.derived_records}, out, indent=2)

    def finish_diagnosis(self, repair_plan):
        """Propagate parent tags to buffers without scoring them as families."""
        expected = {row["accession"] for row in self.family_records
                    if row["curation"] == "uncurated" and row["kept"]}
        if set(repair_plan) != expected:
            raise ValueError("Dfam diagnosis did not return exactly the retained uncurated families")
        for row in self.family_records:
            plan = repair_plan.get(row["accession"])
            if plan:
                row.update(diagnosed=True, diagnostic_tag=plan["tag"],
                           final_class=format_te_label(plan["new_class"], plan["new_superfam"]),
                           output_id=plan["new_header"].split('#', 1)[0])
        derived = {row["input_id"]: row for row in self.derived_records}
        if len(derived) != len(self.derived_records):
            raise ValueError("Duplicate Dfam buffer identifier")
        with open(self.raw_buffers) as fin, open(self.diagnosed_buffers, "w") as fout:
            for line in fin:
                if line.startswith('>'):
                    key = line[1:].split('#', 1)[0]
                    row = derived[key]
                    parent = repair_plan[row["parent_accession"]]
                    output_id = f"Dfam_{parent['tag']}_{key}"
                    row.update(diagnostic_tag=parent["tag"], output_id=output_id,
                               parent_output_id=parent["new_header"].split('#', 1)[0])
                    fout.write(f">{output_id}#buffer parent={row['parent_accession']}\n")
                else:
                    fout.write(line)
        self._write_records()
        return self.diagnosed_buffers

    @property
    def stats(self):
        """Provenance of this extraction, folded into 04.report/merge_stats.json."""
        return {
            **self.database.provenance,
            'tax_id': self.tax_id,
            'required_partitions': self.required_partitions,
            'curation': self.curation,
            'keep_unknown': self.keep_unknown,
            'keep_unknown_scope': 'all',
            'diagnose_uncurated': self.diagnose_uncurated,
            'uncurated_sent_to_diagnosis': self.diagnostic_count,
            'uncurated_buffer_sequences': len(self.derived_records),
            'record_metadata': self.records_path if self.diagnose_uncurated else None,
            'families_parsed': self.n_records,
            'dropped_unknown_class': self.n_dropped,
            'families_kept': self.n_written,
            'uncurated_available': self.uncurated_available,
        }

    def _count_uncurated(self):
        """
        Return the number of uncurated lineage-specific families famdb holds for
        this TaxID, or None if the probe could not be completed. Never fatal:
        this is diagnostic output only.
        """
        try:
            self.database.validate_taxon(self.tax_id, "uncurated")
        except ValueError:
            return None
        cmd = [self.famdb_python, "-B", self.famdb_path, "-i", self.dfam_db,
               "lineage", "-a", "-d", "-u", "-f", "totals", self.tax_id]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        except Exception:
            return None
        if proc.returncode != 0:
            return None
        match = re.search(r"(\d+)\s+lineage-specific entries", proc.stdout)
        return int(match.group(1)) if match else None

    def _warn_if_sparse(self):
        """
        Guard against a silent near-empty Dfam contribution. Many lineages
        (most plant genomes among them) hold no curated families at all, in
        which case the default 'curated' mode yields only a handful of
        root-level ancestral entries without any error being raised.
        """
        if self.curation != "curated" or self.n_written >= self.SPARSE_THRESHOLD:
            return

        print(f"\n[Warning] Only {self.n_written} Dfam families were retained for TaxID "
              f"{self.tax_id} in 'curated' mode.")
        self.uncurated_available = self._count_uncurated()

        if self.uncurated_available is None:
            print("[Warning] Could not probe the uncurated family count. Verify that the "
                  "FamDB partition covering this lineage is present in --dfam_db.")
        elif self.uncurated_available > 0:
            print(f"[Warning] Dfam holds {self.uncurated_available} uncurated (DR) families "
                  f"for this lineage. Re-run with --dfam_curation all (or uncurated) to "
                  f"include them.")
        else:
            print("[Warning] Dfam holds no uncurated families for this lineage either. The "
                  "low count is expected unless a FamDB partition is missing.")

    def run(self):
        """Execute extraction, conversion, and cleaning process"""
        print(f"\n[Module: DfamFetcher] Processing TaxID: {self.tax_id}")
        print(f"Using Python: {self.famdb_python}")
        print(f"Dfam release: {self.database.db_version} | FamDB format: {self.database.format_version}")
        print(f"Using Internal FamDB {self.database.reader_version}: {self.famdb_path}")
        print(f"Required partitions present: {', '.join(self.required_partitions)}")
        print(f"Curation mode: {self.curation} | Keep Dfam Unknown families: {self.keep_unknown}")

        cmd_famdb = self.database.export_command(self.tax_id, self.curation)
        print("==> Extracting EMBL data from Dfam...")
        with open(self.temp_embl, "w") as output:
            proc = subprocess.run(cmd_famdb, stdout=output, stderr=subprocess.PIPE, text=True)
        # FamDB can print an exception while returning zero. Do not accept it
        # merely because some records were written before that exception.
        if (proc.returncode != 0
                or re.search(r"Traceback \(most recent call last\)|(?:^|\n).*ERROR", proc.stderr)
                or "found in index but missing from all loaded component files" in proc.stderr):
            raise ValueError(f"FamDB extraction failed (exit {proc.returncode}): {proc.stderr.strip()}")
        if proc.stderr:
            print(proc.stderr.rstrip(), file=sys.stderr)

        if not os.path.exists(self.temp_embl):
            raise FileNotFoundError(f"FamDB export file was not created: {self.temp_embl}")

        print(f"==> Converting EMBL to FASTA (Internal Python Parser)...")
        raw_fa = self.temp_raw_fa if self.keep_tmp else None
        self._embl_to_fasta(self.temp_embl, self.output_fasta, raw_fa)
        if self.n_records == 0:
            if self.database.has_consensus_families(self.tax_id, self.curation):
                raise ValueError(
                    f"FamDB returned no EMBL family records for TaxID {self.tax_id} "
                    f"({self.curation}), but matching consensus families exist in the database."
                )
            print(f"[Info] No consensus families match TaxID {self.tax_id} "
                  f"in '{self.curation}' mode; producing an empty library.")

        print(f"==> Families parsed: {self.n_records} | dropped (Unknown class): "
              f"{self.n_dropped} | kept: {self.n_written}")

        self._warn_if_sparse()

        if self.keep_tmp:
            print(f"==> Intermediate files kept: {self.temp_embl}, {self.temp_raw_fa}")
        elif os.path.exists(self.temp_embl):
            os.remove(self.temp_embl)

        print(f"Dfam data extraction completed: {self.output_fasta}")
        return self.output_fasta
