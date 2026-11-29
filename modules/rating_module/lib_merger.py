import os
import json
import re
from utils.common import ensure_dir

class RawLibraryMerger:
    def __init__(self, inputs, output_dir, report_dir, provenance=None):
        """
        Initializes the pre-clustering merger for Step 1.
        Args:
            inputs (dict): Dictionary containing paths to processed fasta files:
                           Old source keys plus optional 'dfam_uncurated'
                           (diagnosed families) and 'dfam_buffers' (derived records).
            output_dir (str): Path to '03.merge_db/'
            report_dir (str): Path to '04.report/' for dumping merge statistics
            provenance (dict): Optional per-source extraction settings and counters
                               (e.g. the Dfam curation mode), recorded verbatim in
                               merge_stats.json so that a run's public-database
                               scope stays reproducible from the report alone.
        """
        self.inputs = inputs
        self.provenance = provenance or {}
        self.output_dir = ensure_dir(output_dir)
        self.report_dir = ensure_dir(report_dir)
        
        self.merged_raw = os.path.join(self.output_dir, "step1_combined_raw.fa")
        self.stats_json = os.path.join(self.report_dir, "merge_stats.json")

    def run(self):
        """Executes the raw merge and gathers basic tagging statistics."""
        print("\n" + "="*60)
        print("[Module: RawLibraryMerger] Assembling Combined Library")
        print("="*60)
        
        stats = {
            'Public_DB': {'Repbase': 0, 'Dfam': 0},
            'Denovo_DB': {
                'HiTE': {'Confirmed': 0, 'Corrected': 0, 'Recovered': 0, 'Exempted': 0, 'Unverified': 0},
                'EDTA': {'Confirmed': 0, 'Corrected': 0, 'Recovered': 0, 'Exempted': 0, 'Unverified': 0},
                'RM2':  {'Confirmed': 0, 'Corrected': 0, 'Recovered': 0, 'Exempted': 0, 'Unverified': 0}
            },
            'Total_Sequences': 0
        }

        source_totals = {name: 0 for name in ('Repbase', 'Dfam', 'HiTE', 'EDTA', 'RM2')}
        diagnosed_path = self.inputs.get('dfam_uncurated')
        buffers_path = self.inputs.get('dfam_buffers')
        has_dfam_diagnosis = bool(diagnosed_path or buffers_path)
        if diagnosed_path:
            if not os.path.isfile(diagnosed_path):
                raise ValueError(f"Diagnosed Dfam input does not exist: {diagnosed_path}")
            stats['Diagnosed_DB'] = {'Dfam': dict.fromkeys(
                ('Confirmed', 'Corrected', 'Recovered', 'Exempted', 'Unverified'), 0)}
        if buffers_path:
            if not os.path.isfile(buffers_path):
                raise ValueError(f"Derived Dfam input does not exist: {buffers_path}")
            stats['Derived_DB'] = {'Dfam': 0}

        # Kept out of 'Public_DB': the HTML reporter renders one row per key there.
        if self.provenance:
            stats['Public_DB_Provenance'] = self.provenance

        with open(self.merged_raw, 'w') as fout:
            # 1. Process Public Databases
            for pub in ['repbase', 'dfam']:
                path = self.inputs.get(pub)
                if path and os.path.exists(path):
                    print(f"  --> Appending {pub.capitalize()}...")
                    count = 0
                    with open(path, 'r') as fin:
                        for line in fin:
                            fout.write(line)
                            if line.startswith(">"):
                                count += 1
                    stats['Public_DB'][pub.capitalize()] = count
                    source_totals[pub.capitalize()] += count
                    stats['Total_Sequences'] += count

            # 2. Process Denovo Databases
            for denovo in ['hite', 'edta', 'rm2']:
                path = self.inputs.get(denovo)
                db_name = 'RM2' if denovo == 'rm2' else denovo.upper()
                if denovo == 'hite': db_name = 'HiTE'
                
                if path and os.path.exists(path):
                    print(f"  --> Appending {db_name} and parsing diagnostic tags...")
                    with open(path, 'r') as fin:
                        for line in fin:
                            fout.write(line)
                            if line.startswith(">"):
                                stats['Total_Sequences'] += 1
                                source_totals[db_name] += 1
                                
                                # Expected header format: >Software_Tag_ID#Class/Superfamily
                                # Example: >RM2_Confirmed_rnd-5...
                                header = line[1:].strip()
                                parts = header.split('_', 2)
                                
                                if len(parts) >= 2:
                                    tag = parts[1]
                                    if tag in stats['Denovo_DB'][db_name]:
                                        stats['Denovo_DB'][db_name][tag] += 1

            # Dfam remains a public source even when its uncurated families
            # share the de novo diagnosis engine. Derived buffers are not families.
            parents = {}
            if diagnosed_path:
                with open(diagnosed_path, 'r') as fin:
                    for line in fin:
                        if line.startswith('>'):
                            token = line[1:].split()[0]
                            identifier, separator, label = token.partition('#')
                            match = re.fullmatch(
                                r'Dfam_(Confirmed|Corrected|Recovered|Exempted|Unverified)_(DR[0-9]+)',
                                identifier)
                            if not match or not separator or label == 'buffer':
                                raise ValueError(f"Invalid diagnosed Dfam family header: {line.strip()}")
                            tag, accession = match.groups()
                            if accession in parents:
                                raise ValueError(f"Duplicate diagnosed Dfam accession: {accession}")
                            parents[accession] = tag
                            stats['Diagnosed_DB']['Dfam'][tag] += 1
                            stats['Total_Sequences'] += 1
                            source_totals['Dfam'] += 1
                        fout.write(line)
            if buffers_path:
                seen_buffers = set()
                with open(buffers_path, 'r') as fin:
                    for line in fin:
                        if line.startswith('>'):
                            token = line[1:].split()[0]
                            identifier, separator, label = token.partition('#')
                            match = re.fullmatch(
                                r'Dfam_(Confirmed|Corrected|Recovered|Exempted|Unverified)_(DR[0-9]+)_buffer_(?:full|[0-9]+_[0-9]+)',
                                identifier)
                            if not match or not separator or label != 'buffer':
                                raise ValueError(f"Invalid derived Dfam buffer header: {line.strip()}")
                            tag, accession = match.groups()
                            if parents.get(accession) != tag:
                                raise ValueError(f"Dfam buffer has no matching diagnosed parent/tag: {identifier}")
                            if identifier in seen_buffers:
                                raise ValueError(f"Duplicate derived Dfam buffer ID: {identifier}")
                            seen_buffers.add(identifier)
                            stats['Derived_DB']['Dfam'] += 1
                            stats['Total_Sequences'] += 1
                            source_totals['Dfam'] += 1
                        fout.write(line)

        if has_dfam_diagnosis:
            stats['Source_Totals'] = source_totals
            if sum(source_totals.values()) != stats['Total_Sequences']:
                raise ValueError('Merged source counts do not match the pooled sequence count')

        # Dump merge statistics to JSON for the HTML reporter
        with open(self.stats_json, 'w') as f:
            json.dump(stats, f, indent=4)
            
        print(f"\n[Raw Merge Complete]")
        print(f"Total Sequences Pooled: {stats['Total_Sequences']}")
        print(f"Output saved to: {self.merged_raw}")
        print(f"Merge statistics saved to: {self.stats_json}")
        
        return self.merged_raw
