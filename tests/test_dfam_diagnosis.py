"""Synthetic Dfam diagnostics integration tests; no external scientific tools."""
import sys
sys.dont_write_bytecode = True

from contextlib import ExitStack
import importlib.util
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from modules.rating_module.dfam_fetcher import DfamFetcher
from modules.rating_module.normalizer import TEDictionary
from modules.build.library_filter import LibraryFilter

ROOT = Path(__file__).resolve().parents[1]
MAPPING = ROOT / 'modules/rating_module/te_mapping_rules.tsv'


def embl_record(accession, label, sequence='acgtacgtacgtacgtacgt', buffer=False):
    parts = label.split('/', 1)
    kind, subtype = parts[0], parts[1] if len(parts) == 2 else ''
    return (
        f'ID   {accession}; SV 1; linear; DNA; STD; UNC; {len(sequence)} BP.\n'
        f'NM   Name_{accession}\nAC   {accession};\n'
        f'DE   Synthetic {accession}\nCC   Type: {kind}\nCC   SubType: {subtype}\n'
        'CC   Species: Synthetic species\nCC   SearchStages: 1\n'
        + ('CC   BufferStages: 1,2[2-5]\n' if buffer else '')
        + f'SQ   Sequence {len(sequence)} BP;\n     {sequence} {len(sequence)}\n//\n'
    )


MIXED = ''.join((
    embl_record('DF000000001', 'LINE/L1', buffer=True),
    embl_record('DR000000001', 'LTR/Gypsy', buffer=True),
    embl_record('DR000000002', 'LINE/L1'),
    embl_record('DR000000003', 'Unknown'),
    embl_record('DR000000004', 'SINE/Alu'),
    embl_record('DR000000005', 'LINE/L1', 'acgt' * 300),
    embl_record('DR000000006', 'Unknown/Strange'),
))


def fasta_records(path):
    records = []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            records.append([line[1:], ''])
        elif line.strip():
            records[-1][1] += line.strip()
    return records


class DfamDiagnosisTests(unittest.TestCase):
    def setUp(self):
        base = os.environ.get('TMPDIR')
        if not base or not Path(base).is_dir():
            raise RuntimeError('Set TMPDIR to an existing approved project directory')
        self.tmp = tempfile.TemporaryDirectory(prefix='dfam_diag_', dir=base)
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.dictionary = TEDictionary(str(MAPPING))
        self.database = SimpleNamespace(
            directory=str(self.base / 'database'),
            reader_path='/synthetic/famdb.py',
            reader_version='3.0.0',
            db_version='4.0',
            format_version='3.0.0',
            provenance={'db_version': '4.0', 'famdb_format_version': '3.0.0'},
            validate_taxon=lambda tax, curation: ['0', 'cc.0', 'uc.0'],
            has_consensus_families=lambda tax, curation: True,
            export_command=lambda tax, curation: ['python', '/synthetic/famdb.py', 'families', str(tax)],
        )
        self.args = SimpleNamespace(threads=1, te_db='rexdb-metazoa', mapping=str(MAPPING))
        self.counter = 0

    def test_sparse_warning_reports_small_positive_uncurated_count(self):
        fetcher = self.extract(diagnose=False, curation='curated')
        fetcher.n_written = 9
        with patch.object(fetcher, '_count_uncurated', return_value=2), patch('builtins.print') as output:
            fetcher._warn_if_sparse()
        output.assert_any_call(
            "[Warning] Dfam holds 2 uncurated (DR) families for this lineage. "
            "Re-run with --dfam_curation all (or uncurated) to include them."
        )

    def extract(self, payload=MIXED, diagnose=True, keep_unknown=False, curation='all'):
        self.counter += 1
        output = self.base / f'extract{self.counter}'
        fetcher = DfamFetcher(
            self.database.directory, '7955', None, str(output), self.dictionary,
            curation=curation, keep_unknown=keep_unknown, database=self.database,
            diagnose_uncurated=diagnose,
        )
        def export(command, **kwargs):
            kwargs['stdout'].write(payload)
            return SimpleNamespace(returncode=0, stderr='')
        with patch('modules.rating_module.dfam_fetcher.subprocess.run', side_effect=export), \
             patch.object(fetcher, '_warn_if_sparse'):
            fetcher.run()
        return fetcher

    def fake_tesorter(self, fasta, outdir, threads, db, prefix):
        self.assertEqual(prefix, 'Dfam')
        identifiers = [h.split('#', 1)[0] for h, seq in fasta_records(fasta)]
        self.assertEqual(len(identifiers), len(set(identifiers)))
        self.assertTrue(all(identifier.startswith('DR') for identifier in identifiers))
        calls = {
            'DR000000001': ('LTR', 'Gypsy'),
            'DR000000002': ('LTR', 'Copia'),
            'DR000000003': ('LINE', 'L1'),
        }
        with open(Path(outdir) / f'{prefix}.cls.tsv', 'w') as handle:
            handle.write('#TE\tOrder\tSuperfamily\tClade\tComplete\tStrand\tDomains\n')
            for identifier in identifiers:
                if identifier in calls:
                    kind, subtype = calls[identifier]
                    handle.write(f'{identifier}\t{kind}\t{subtype}\tNA\tyes\t+\tRT\n')

    def evaluate(self, fetcher):
        from modules.rating_module.evaluator import evaluate_library
        output = self.base / f'evaluate{self.counter}'
        output.mkdir()
        with patch('modules.rating_module.evaluator.run_tesorter', side_effect=self.fake_tesorter) as runner:
            result = evaluate_library('Dfam', fetcher.diagnostic_fasta, str(output), self.args, self.dictionary)
        return result, runner.call_count

    def load_main(self):
        spec = importlib.util.spec_from_file_location('rlb_diagnosis_test_main', ROOT / 'RepLibBuilder.py')
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module

    def test_unknown_default_filters_both_plain_and_unknown_subtype(self):
        fetcher = self.extract()
        ids = [h.split('#', 1)[0] for h, seq in fasta_records(fetcher.diagnostic_fasta)]
        self.assertEqual(fetcher.diagnostic_count, 4)
        self.assertEqual(set(ids), {'DR000000001', 'DR000000002', 'DR000000004', 'DR000000005'})
        self.assertEqual(fetcher.n_dropped, 2)

    def test_explicit_keep_unknown_passes_unknown_families_to_diagnosis(self):
        fetcher = self.extract(keep_unknown=True)
        self.assertEqual(fetcher.diagnostic_count, 6)
        self.assertEqual(fetcher.n_dropped, 0)
        self.assertIn('DR000000003#Unknown', Path(fetcher.diagnostic_fasta).read_text())

    def unknown_scope_payload(self):
        return ''.join((
            embl_record('DF000000007', 'Unknown', buffer=True),
            embl_record('DR000000003', 'Unknown', buffer=True),
            embl_record('DR000000006', 'Unknown/Strange', buffer=True),
            embl_record('DF000000008', 'LINE/L1'),
        ))

    def test_unknown_default_drops_curated_and_uncurated_families_with_buffers(self):
        for diagnose in (False, True):
            with self.subTest(diagnose=diagnose):
                fetcher = self.extract(self.unknown_scope_payload(), diagnose=diagnose)
                self.assertEqual(fetcher.n_dropped, 3)
                self.assertEqual(fetcher.n_written, 1)
                self.assertEqual(fetcher.diagnostic_count, 0)
                records = fasta_records(fetcher.output_fasta)
                self.assertEqual(len(records), 1)
                self.assertTrue(records[0][0].startswith('Dfam_DF000000008#'))
                if diagnose:
                    self.assertEqual(fasta_records(fetcher.diagnostic_fasta), [])
                    self.assertEqual(fasta_records(fetcher.raw_buffers), [])

    def test_keep_unknown_retains_both_curations_and_diagnoses_only_uncurated(self):
        fetcher = self.extract(self.unknown_scope_payload(), keep_unknown=True)
        self.assertEqual(fetcher.n_dropped, 0)
        self.assertEqual(fetcher.n_written, 4)
        self.assertEqual(fetcher.diagnostic_count, 2)
        self.assertEqual([h for h, seq in fasta_records(fetcher.diagnostic_fasta)], [
            'DR000000003#Unknown', 'DR000000006#Unknown/Strange',
        ])
        bypass_records = fasta_records(fetcher.output_fasta)
        self.assertEqual(len(bypass_records), 4)
        self.assertTrue(any(h.startswith('Dfam_DF000000007#Unknown ') for h, seq in bypass_records))
        self.assertEqual(sum('#buffer' in h for h, seq in bypass_records), 2)
        self.assertFalse(any('DR000000003' in h or 'DR000000006' in h for h, seq in bypass_records))
        (repaired, report, plan), calls = self.evaluate(fetcher)
        self.assertEqual(calls, 1)
        self.assertEqual({key: row['tag'] for key, row in plan.items()}, {
            'DR000000003': 'Recovered', 'DR000000006': 'Unverified',
        })
        buffers = fetcher.finish_diagnosis(plan)
        self.assertEqual(len(fasta_records(buffers)), 4)
        self.assertNotIn('DF000000007', Path(buffers).read_text())
        metadata = json.loads(Path(fetcher.records_path).read_text())
        curated = next(row for row in metadata['families'] if row['accession'] == 'DF000000007')
        self.assertTrue(curated['kept'])
        self.assertFalse(curated['diagnosed'])
        self.assertEqual(curated['curation'], 'curated')
        self.assertEqual(curated['final_class'], 'Unknown')
        self.assertEqual(fetcher.stats['keep_unknown_scope'], 'all')

    def test_keep_unknown_retains_both_curations_with_buffers_when_diagnosis_is_skipped(self):
        fetcher = self.extract(self.unknown_scope_payload(), diagnose=False, keep_unknown=True)
        records = fasta_records(fetcher.output_fasta)
        self.assertEqual(len(records), 10)
        self.assertEqual(fetcher.n_dropped, 0)
        self.assertEqual(fetcher.n_written, 4)
        self.assertEqual(fetcher.diagnostic_count, 0)
        text = Path(fetcher.output_fasta).read_text()
        self.assertIn('>Dfam_DF000000007#Unknown ', text)
        self.assertIn('>Dfam_DR000000003#Unknown ', text)
        self.assertIn('>Dfam_DR000000006#Unknown/Strange ', text)
        self.assertEqual(sum('#buffer' in header for header, seq in records), 6)
        self.assertEqual(fetcher.stats['keep_unknown_scope'], 'all')

    def test_keep_unknown_cli_requires_database_before_creating_output(self):
        module = self.load_main()
        for curation in (None, 'curated', 'uncurated', 'all'):
            with self.subTest(curation=curation):
                arguments = ['--dfam_keep_unknown']
                if curation is not None:
                    arguments += ['--dfam_curation', curation]
                self.counter += 1
                output = self.base / f'keep_invalid{self.counter}'
                args = module.setup_parsers().parse_args(['evaluate', '-o', str(output)] + arguments)
                with patch.object(module, 'DfamDatabase', return_value=self.database) as database:
                    with self.assertRaisesRegex(ValueError, '--dfam_keep_unknown requires --dfam_db'):
                        module.run_evaluate(args)
                    database.assert_not_called()
                self.assertFalse(output.exists())

    def test_keep_unknown_cli_is_independent_of_skip_for_both_uncurated_modes(self):
        for curation in ('uncurated', 'all'):
            payload = embl_record('DR000000003', 'Unknown', buffer=True)
            if curation == 'all':
                payload += embl_record('DF000000007', 'Unknown', buffer=True)
            for skip in (False, True):
                with self.subTest(curation=curation, skip=skip):
                    self.counter += 1
                    output, calls = self.run_fake_main(payload, skip=skip, curation=curation, keep_unknown=True)
                    self.assertEqual(calls, 0 if skip else 1)
                    stats = json.loads((output / '04.report/merge_stats.json').read_text())
                    self.assertEqual(stats['Total_Sequences'], 6 if curation == 'all' else 3)
                    provenance = stats['Public_DB_Provenance']['Dfam']
                    self.assertTrue(provenance['keep_unknown'])
                    self.assertEqual(provenance['keep_unknown_scope'], 'all')
                    combined = (output / '03.merge_db/step1_combined_raw.fa').read_text()
                    if curation == 'all':
                        self.assertIn('>Dfam_DF000000007#Unknown ', combined)
                    if skip:
                        self.assertIn('>Dfam_DR000000003#Unknown ', combined)
                        self.assertEqual(stats['Public_DB']['Dfam'], stats['Total_Sequences'])
                    else:
                        self.assertIn('>Dfam_Recovered_DR000000003#LINE/L1', combined)
                        self.assertEqual(sum(stats['Diagnosed_DB']['Dfam'].values()), 1)
                        self.assertEqual(stats['Derived_DB']['Dfam'], 2)
                        self.assertEqual(stats['Public_DB'].get('Dfam', 0), 3 if curation == 'all' else 0)

    def test_keep_unknown_cli_accepts_default_and_explicit_curated_without_diagnosis(self):
        payload = (embl_record('DF000000007', 'Unknown', buffer=True)
                   + embl_record('DF000000009', 'Unknown/Strange', buffer=True))
        for curation in (None, 'curated'):
            with self.subTest(curation=curation):
                self.counter += 1
                output, calls = self.run_fake_main(payload, curation=curation, keep_unknown=True)
                self.assertEqual(calls, 0)
                stats = json.loads((output / '04.report/merge_stats.json').read_text())
                self.assertEqual(stats['Public_DB']['Dfam'], 6)
                self.assertEqual(stats['Total_Sequences'], 6)
                self.assertEqual(sum(stats.get('Diagnosed_DB', {}).get('Dfam', {}).values()), 0)
                provenance = stats['Public_DB_Provenance']['Dfam']
                self.assertTrue(provenance['keep_unknown'])
                self.assertEqual(provenance['keep_unknown_scope'], 'all')
                records = fasta_records(output / '03.merge_db/step1_combined_raw.fa')
                self.assertEqual(sum('#buffer' in h for h, seq in records), 4)
                self.assertTrue(any(h.startswith('Dfam_DF000000007#Unknown ') for h, seq in records))
                self.assertTrue(any(h.startswith('Dfam_DF000000009#Unknown/Strange ') for h, seq in records))

    def test_keep_unknown_direct_api_accepts_curated_with_buffers(self):
        payload = (embl_record('DF000000007', 'Unknown', buffer=True)
                   + embl_record('DF000000009', 'Unknown/Strange', buffer=True))
        fetcher = self.extract(payload, diagnose=False, keep_unknown=True, curation='curated')
        self.assertEqual(fetcher.n_dropped, 0)
        self.assertEqual(fetcher.n_written, 2)
        self.assertEqual(fetcher.diagnostic_count, 0)
        records = fasta_records(fetcher.output_fasta)
        self.assertEqual(len(records), 6)
        self.assertEqual(sum('#buffer' in h for h, seq in records), 4)
        self.assertEqual(fetcher.stats['keep_unknown_scope'], 'all')

    def test_diagnostic_input_uses_accessions_and_original_classes(self):
        fetcher = self.extract()
        records = fasta_records(fetcher.diagnostic_fasta)
        self.assertTrue(all(h.startswith('DR') for h, seq in records))
        self.assertTrue(all('#buffer' not in h for h, seq in records))
        self.assertIn('DR000000001#LTR/Gypsy', [h for h, seq in records])
        self.assertIn('DR000000002#LINE/L1', [h for h, seq in records])

    def test_all_mode_bypasses_curated_and_sends_only_uncurated(self):
        fetcher = self.extract()
        bypass = Path(fetcher.output_fasta).read_text()
        self.assertIn('>Dfam_DF000000001#LINE/L1', bypass)
        self.assertNotIn('>Dfam_DR', bypass)
        self.assertEqual(len(fasta_records(fetcher.output_fasta)), 3)
        self.assertEqual(len(fetcher.family_records), 7)

    def test_curated_output_is_byte_identical_with_diagnostic_mode(self):
        payload = embl_record('DF000000001', 'LINE/L1', buffer=True)
        legacy = self.extract(payload, diagnose=False, curation='curated')
        new = self.extract(payload, diagnose=True, curation='curated')
        self.assertEqual(Path(legacy.output_fasta).read_bytes(), Path(new.output_fasta).read_bytes())
        self.assertEqual(new.diagnostic_count, 0)

    def test_skip_output_preserves_legacy_header_and_buffer_bytes(self):
        payload = embl_record('DR000000001', 'LTR/Gypsy', buffer=True)
        legacy = self.extract(payload, diagnose=False, curation='uncurated')
        records = fasta_records(legacy.output_fasta)
        self.assertEqual([h.split()[0] for h, seq in records], [
            'Dfam_DR000000001#LTR/Gypsy',
            'Dfam_DR000000001#buffer',
            'Dfam_DR000000001_2_5#buffer',
        ])
        self.assertEqual([seq for h, seq in records], ['acgtacgtacgtacgtacgt', 'acgtacgtacgtacgtacgt', 'cgta'])
        self.assertEqual(legacy.diagnostic_count, 0)

    def test_default_unknown_filter_applies_even_when_skipping_diagnosis(self):
        fetcher = self.extract(diagnose=False)
        text = Path(fetcher.output_fasta).read_text()
        self.assertNotIn('DR000000003', text)
        self.assertNotIn('DR000000006', text)
        self.assertEqual(fetcher.n_dropped, 2)


    def test_auxiliary_accessions_follow_upstream_curation_and_global_unknown_policy(self):
        payload = ''.join((
            embl_record('tRNA-Gly', 'tRNA'),
            embl_record('IS1', 'DNA/IS3'),
            embl_record('DR12345678', 'LINE/L1'),
            embl_record('DR1234567890', 'LINE/L1'),
            embl_record('DR000000001', 'LTR/Gypsy'),
            embl_record('AuxUnknown', 'Unknown', buffer=True),
        ))
        for keep_unknown in (False, True):
            with self.subTest(keep_unknown=keep_unknown):
                self.counter += 1
                with patch.object(self.database, 'has_consensus_families') as probe:
                    output, calls = self.run_fake_main(payload, keep_unknown=keep_unknown)
                probe.assert_not_called()
                self.assertEqual(calls, 1)
                records = fasta_records(output / '03.merge_db/step1_combined_raw.fa')
                tokens = [header.split()[0] for header, sequence in records]
                for accession in ('tRNA-Gly', 'IS1', 'DR12345678', 'DR1234567890'):
                    self.assertTrue(any(token.startswith(f'Dfam_{accession}#') for token in tokens))
                    self.assertFalse(any(f'_Confirmed_{accession}#' in token for token in tokens))
                self.assertIn('Dfam_Confirmed_DR000000001#LTR/Gypsy', tokens)
                if keep_unknown:
                    self.assertIn('Dfam_AuxUnknown#Unknown', tokens)
                    self.assertIn('Dfam_AuxUnknown#buffer', tokens)
                    self.assertIn('Dfam_AuxUnknown_2_5#buffer', tokens)
                else:
                    self.assertFalse(any('AuxUnknown' in token for token in tokens))
                report = output / '04.report'
                metrics = json.loads((report / 'evaluation_report.json').read_text())
                stats = json.loads((report / 'merge_stats.json').read_text())
                self.assertEqual(metrics['Dfam']['1_Confidence_Index']['Total_Count'], 1)
                self.assertEqual(stats['Public_DB']['Dfam'], 7 if keep_unknown else 4)
                self.assertEqual(stats['Total_Sequences'], 8 if keep_unknown else 5)
                metadata = json.loads((output / '01.public_db/Dfam/Dfam_records.json').read_text())
                by_accession = {row['accession']: row for row in metadata['families']}
                self.assertEqual(len(by_accession), 6)
                for accession in ('tRNA-Gly', 'IS1', 'DR12345678', 'DR1234567890', 'AuxUnknown'):
                    self.assertEqual(by_accession[accession]['curation'], 'curated')
                    self.assertFalse(by_accession[accession]['diagnosed'])
                self.assertEqual(by_accession['DR000000001']['curation'], 'uncurated')
                self.assertTrue(by_accession['DR000000001']['diagnosed'])
                self.assertEqual(by_accession['AuxUnknown']['kept'], keep_unknown)

    def test_duplicate_auxiliary_accessions_still_fail_in_diagnostic_mode(self):
        payload = embl_record('IS1', 'DNA/IS3') * 2
        with self.assertRaisesRegex(ValueError, 'Duplicate Dfam accession'):
            self.extract(payload)

    def test_metadata_confirmed_empty_export_produces_valid_empty_reports(self):
        cases = (
            ('curated', False),
            ('uncurated', False),
            ('uncurated', True),
            ('all', False),
            ('all', True),
        )
        for payload in ('', 'CC   Dfam synthetic copyright header only.\n'):
            for curation, skip in cases:
                with self.subTest(payload=payload, curation=curation, skip=skip):
                    self.counter += 1
                    with patch.object(self.database, 'has_consensus_families', return_value=False) as probe:
                        output, calls = self.run_fake_main(payload, curation=curation, skip=skip)
                    probe.assert_called_once_with('7955', curation)
                    self.assertEqual(calls, 0)
                    self.assertEqual((output / '03.merge_db/step1_combined_raw.fa').read_text(), '')
                    report = output / '04.report'
                    stats = json.loads((report / 'merge_stats.json').read_text())
                    self.assertEqual(stats['Total_Sequences'], 0)
                    self.assertEqual(stats['Public_DB']['Dfam'], 0)
                    provenance = stats['Public_DB_Provenance']['Dfam']
                    self.assertEqual(provenance['families_parsed'], 0)
                    self.assertEqual(provenance['families_kept'], 0)
                    self.assertEqual(provenance['dropped_unknown_class'], 0)
                    evaluation = json.loads((report / 'evaluation_report.json').read_text())
                    html = (report / 'evaluation_report.html').read_text()
                    if curation in ('all', 'uncurated') and not skip:
                        self.assertEqual(evaluation['Dfam']['1_Confidence_Index']['Total_Count'], 0)
                        self.assertEqual(evaluation['Dfam']['4_Post_Repair_Yield']['Total_Sequences'], 0)
                        self.assertIn('No retained families were available for diagnosis.', html)
                    else:
                        self.assertEqual(evaluation, {})
                        self.assertIn('No families were diagnosed in this run.', html)

    def test_unexpected_empty_export_is_rejected_when_metadata_has_consensus(self):
        for payload in ('', 'CC   Dfam synthetic copyright header only.\n'):
            with self.subTest(payload=payload):
                self.counter += 1
                with patch.object(self.database, 'has_consensus_families', return_value=True) as probe:
                    with self.assertRaises(ValueError):
                        self.run_fake_main(payload, curation='uncurated')
                probe.assert_called_once_with('7955', 'uncurated')

    def test_missing_export_file_is_not_accepted_as_a_metadata_confirmed_empty_set(self):
        output = self.base / 'missing_export'
        fetcher = DfamFetcher(
            self.database.directory,
            '7955',
            None,
            str(output),
            self.dictionary,
            curation='uncurated',
            database=self.database,
            diagnose_uncurated=True,
        )
        def remove_export(command, **kwargs):
            Path(kwargs['stdout'].name).unlink()
            return SimpleNamespace(returncode=0, stderr='')
        with patch.object(self.database, 'has_consensus_families', return_value=False) as probe, \
             patch('modules.rating_module.dfam_fetcher.subprocess.run', side_effect=remove_export):
            with self.assertRaises(FileNotFoundError):
                fetcher.run()
        probe.assert_not_called()

    def test_empty_export_does_not_hide_corrupt_consensus_metadata(self):
        for payload in ('', 'CC   Dfam synthetic copyright header only.\n'):
            with self.subTest(payload=payload):
                self.counter += 1
                with patch.object(
                    self.database,
                    'has_consensus_families',
                    side_effect=ValueError('Synthetic consensus metadata is corrupt'),
                ) as probe:
                    with self.assertRaisesRegex(ValueError, 'Synthetic consensus metadata is corrupt'):
                        self.run_fake_main(payload, curation='uncurated')
                probe.assert_called_once_with('7955', 'uncurated')


    def test_all_five_diagnostic_tags_are_reused(self):
        fetcher = self.extract(keep_unknown=True)
        (repaired, report, plan), calls = self.evaluate(fetcher)
        self.assertEqual(calls, 1)
        tags = {identifier: row['tag'] for identifier, row in plan.items()}
        self.assertEqual(tags, {
            'DR000000001': 'Confirmed', 'DR000000002': 'Corrected',
            'DR000000003': 'Recovered', 'DR000000004': 'Exempted',
            'DR000000005': 'Unverified', 'DR000000006': 'Unverified',
        })
        self.assertEqual(report['1_Confidence_Index']['Total_Count'], 6)
        self.assertEqual(sum(report['2_Repair_Statistics']['Counts'].values()), 6)
        self.assertEqual(len(fasta_records(repaired)), 6)
        self.assertTrue(all('Dfam_Dfam_' not in h and not h.startswith('Dfam_Confirmed_Dfam_') for h, seq in fasta_records(repaired)))

    def test_buffers_have_unique_ids_inherit_tags_and_preserve_sequence(self):
        fetcher = self.extract()
        (repaired, report, plan), calls = self.evaluate(fetcher)
        buffers = fetcher.finish_diagnosis(plan)
        records = fasta_records(buffers)
        headers = [h.split('#', 1)[0] for h, seq in records]
        self.assertEqual(len(records), 2)
        self.assertEqual(len(set(headers)), 2)
        self.assertTrue(all(h.startswith('Dfam_Confirmed_DR000000001_buffer_') for h in headers))
        self.assertTrue(all('#buffer' in h for h, seq in records))
        self.assertEqual(sorted(len(seq) for h, seq in records), [4, 20])
        self.assertEqual(report['1_Confidence_Index']['Total_Count'], 4)

    def test_finish_diagnosis_rejects_incomplete_plan(self):
        fetcher = self.extract()
        with self.assertRaises((ValueError, KeyError)):
            fetcher.finish_diagnosis({})

    def test_sidecar_retains_dropped_and_source_metadata(self):
        fetcher = self.extract(keep_unknown=True)
        (repaired, report, plan), calls = self.evaluate(fetcher)
        fetcher.finish_diagnosis(plan)
        text = Path(fetcher.records_path).read_text()
        data = json.loads(text)
        self.assertIn('DR000000003', text)
        self.assertIn('DF000000001', text)
        self.assertIn('Unknown/Strange', text)
        self.assertIn('Name_DR000000001', text)
        self.assertIn('Confirmed', text)
        self.assertIn('Recovered', text)
        self.assertIn('uncurated', text)
        self.assertIn('curated', text)

    def test_default_unknown_dropped_records_remain_in_sidecar(self):
        fetcher = self.extract()
        (repaired, report, plan), calls = self.evaluate(fetcher)
        fetcher.finish_diagnosis(plan)
        text = Path(fetcher.records_path).read_text()
        self.assertIn('DR000000003', text)
        self.assertIn('Unknown', text)
        self.assertIn('DR000000006', text)
        self.assertIn('Unknown/Strange', text)

    def test_empty_uncurated_input_skips_tesorter(self):
        from modules.rating_module.evaluator import evaluate_library
        fetcher = self.extract(embl_record('DR000000001', 'Unknown'))
        output = self.base / 'empty_eval'
        output.mkdir()
        with patch('modules.rating_module.evaluator.run_tesorter') as runner:
            repaired, report, plan = evaluate_library('Dfam', fetcher.diagnostic_fasta, str(output), self.args, self.dictionary)
        runner.assert_not_called()
        self.assertEqual(plan, {})
        self.assertEqual(report['1_Confidence_Index']['Total_Count'], 0)
        self.assertEqual(Path(repaired).read_text(), '')
        self.assertEqual(Path(fetcher.finish_diagnosis(plan)).read_text(), '')

    def test_missing_explicit_fasta_fails_before_creating_output(self):
        module = self.load_main()
        parser = module.setup_parsers()
        output = self.base / 'absent_output'
        missing = str(self.base / 'absent.fa')
        for name in ('repbase', 'hite', 'edta', 'rm2'):
            with self.subTest(name=name):
                args = parser.parse_args(['evaluate', '--' + name, missing, '-o', str(output)])
                with self.assertRaisesRegex(ValueError, '--' + name):
                    module.run_evaluate(args)
                self.assertFalse(output.exists())

    def test_reused_output_prefix_requests_fresh_hmmscan(self):
        from modules.rating_module.tesorter_scorer import run_tesorter
        fasta = self.base / 'input.fa'
        fasta.write_text('>sample\nACGT\n')
        (self.base / 'Dfam.domtbl').write_text('previous scan\n')
        with patch('modules.rating_module.tesorter_scorer.subprocess.check_call') as launch:
            run_tesorter(str(fasta), str(self.base), 1, 'rexdb-metazoa', 'Dfam')
        self.assertIn('-fw', launch.call_args.args[0])

    def test_skip_flag_is_opt_out_and_curation_default_remains_curated(self):
        module = self.load_main()
        args = module.setup_parsers().parse_args(['evaluate', '-o', str(self.base/'unused')])
        self.assertFalse(args.dfam_no_diag)
        self.assertEqual(args.dfam_curation, 'curated')
        self.assertFalse(args.dfam_keep_unknown)

    def test_skip_invalid_combinations_fail_before_creating_output(self):
        module = self.load_main()
        parser = module.setup_parsers()
        for arguments in (
            ['--dfam_no_diag'],
            ['--dfam_no_diag', '--dfam_keep_unknown'],
            ['--dfam_db', self.database.directory, '--tax_id', '7955', '--dfam_no_diag'],
            ['--dfam_db', self.database.directory, '--tax_id', '7955', '--dfam_no_diag', '--dfam_keep_unknown'],
            ['--dfam_db', self.database.directory, '--tax_id', '7955', '--dfam_curation', 'curated', '--dfam_no_diag'],
            ['--dfam_db', self.database.directory, '--tax_id', '7955', '--dfam_curation', 'curated', '--dfam_no_diag', '--dfam_keep_unknown'],
        ):
            self.counter += 1
            output = self.base/f'invalid{self.counter}'
            args = parser.parse_args(['evaluate', '-o', str(output)] + arguments)
            with patch.object(module, 'DfamDatabase', return_value=self.database):
                with self.assertRaises(ValueError):
                    module.run_evaluate(args)
            self.assertFalse(output.exists())

    def run_fake_main(self, payload=MIXED, skip=False, curation='all', keep_unknown=False):
        module = self.load_main()
        output = self.base/f'main{self.counter}'
        arguments = ['evaluate', '--dfam_db', self.database.directory, '--tax_id', '7955', '-o', str(output)]
        if curation is not None:
            arguments += ['--dfam_curation', curation]
        if skip:
            arguments += ['--dfam_no_diag']
        if keep_unknown:
            arguments += ['--dfam_keep_unknown']
        args = module.setup_parsers().parse_args(arguments)
        def export(command, **kwargs):
            kwargs['stdout'].write(payload)
            return SimpleNamespace(returncode=0, stderr='')
        with ExitStack() as stack:
            stack.enter_context(patch.object(module, 'DfamDatabase', return_value=self.database))
            stack.enter_context(patch('modules.rating_module.dfam_fetcher.subprocess.run', side_effect=export))
            runner = stack.enter_context(patch('modules.rating_module.evaluator.run_tesorter', side_effect=self.fake_tesorter))
            stack.enter_context(patch.object(DfamFetcher, '_warn_if_sparse'))
            module.run_evaluate(args)
        return output, runner.call_count

    def test_dfam_only_default_runs_diagnosis_merges_reports_and_build_filters(self):
        output, calls = self.run_fake_main()
        self.assertEqual(calls, 1)
        report = output/'04.report'
        metrics = json.loads((report/'evaluation_report.json').read_text())
        stats = json.loads((report/'merge_stats.json').read_text())
        self.assertEqual(metrics['Dfam']['1_Confidence_Index']['Total_Count'], 4)
        self.assertEqual(sum(stats['Diagnosed_DB']['Dfam'].values()), 4)
        self.assertEqual(stats['Public_DB']['Dfam'], 3)
        self.assertEqual(stats['Derived_DB']['Dfam'], 2)
        self.assertEqual(stats['Total_Sequences'], 9)
        combined = output/'03.merge_db/step1_combined_raw.fa'
        self.assertEqual(len(fasta_records(combined)), 9)
        html = (report/'evaluation_report.html').read_text()
        self.assertIn('Dfam', html)
        self.assertIn('Diagnosed_DB', html)
        self.assertNotIn('mergeData.Denovo_DB[tool][tag]', html)
        filtered = self.base/'filtered.fa'
        LibraryFilter(str(combined), str(filtered), self.dictionary, filter_tag='Confirmed').run()
        records = fasta_records(filtered)
        self.assertEqual(len(records), 6)
        self.assertFalse(any(h.startswith('Dfam_Confirmed_') for h, seq in records))
        self.assertTrue(any(h.startswith('Dfam_DF000000001#') for h, seq in records))

    def test_uncurated_only_without_denovo_generates_complete_quality_report(self):
        payload = (embl_record('DR000000001', 'LTR/Gypsy', buffer=True)
                   + embl_record('DR000000005', 'LINE/L1', 'acgt' * 300))
        output, calls = self.run_fake_main(payload, curation='uncurated')
        self.assertEqual(calls, 1)
        report = output / '04.report'
        metrics = json.loads((report / 'evaluation_report.json').read_text())
        self.assertEqual(set(metrics), {'Dfam'})
        dfam = metrics['Dfam']
        self.assertEqual(dfam['Curation'], 'uncurated')
        self.assertEqual(dfam['1_Confidence_Index']['Total_Count'], 2)
        self.assertEqual(dfam['2_Repair_Statistics']['Counts']['Confirmed'], 1)
        self.assertEqual(dfam['2_Repair_Statistics']['Counts']['Unverified'], 1)
        for stage in ('3_Pre_Repair_Yield', '4_Post_Repair_Yield'):
            self.assertEqual(dfam[stage]['Total_Sequences'], 2)
            self.assertEqual(dfam[stage]['Total_Bases'], 1220)
        self.assertEqual(set(dfam['5_Post_Repair_Lengths']), {'LTR', 'LINE'})
        self.assertEqual(dfam['6_Payload_Score_Percent'], 100.0)
        stats = json.loads((report / 'merge_stats.json').read_text())
        self.assertEqual(stats['Public_DB']['Dfam'], 0)
        self.assertEqual(sum(stats['Diagnosed_DB']['Dfam'].values()), 2)
        self.assertEqual(stats['Derived_DB']['Dfam'], 2)
        self.assertEqual(stats['Total_Sequences'], 4)
        self.assertEqual(len(fasta_records(output / '03.merge_db/step1_combined_raw.fa')), 4)
        html = (report / 'evaluation_report.html').read_text()
        self.assertIn('"Dfam": {"1_Confidence_Index"', html)
        self.assertIn('Dfam uncurated', html)

    def test_uncurated_only_all_unknown_filtered_writes_zero_quality_report(self):
        payload = (embl_record('DR000000003', 'Unknown', buffer=True)
                   + embl_record('DR000000006', 'Unknown/Strange', buffer=True))
        output, calls = self.run_fake_main(payload, curation='uncurated')
        self.assertEqual(calls, 0)
        report = output / '04.report'
        metrics = json.loads((report / 'evaluation_report.json').read_text())
        self.assertEqual(set(metrics), {'Dfam'})
        dfam = metrics['Dfam']
        self.assertEqual(dfam['1_Confidence_Index']['Total_Count'], 0)
        self.assertEqual(dfam['1_Confidence_Index']['Scored_Count'], 0)
        self.assertEqual(sum(dfam['2_Repair_Statistics']['Counts'].values()), 0)
        for stage in ('3_Pre_Repair_Yield', '4_Post_Repair_Yield'):
            self.assertEqual(dfam[stage]['Total_Sequences'], 0)
            self.assertEqual(dfam[stage]['Total_Bases'], 0)
            self.assertEqual(dfam[stage]['Distribution'], {})
        self.assertEqual(dfam['5_Post_Repair_Lengths'], {})
        self.assertEqual(dfam['6_Payload_Score_Percent'], 0.0)
        stats = json.loads((report / 'merge_stats.json').read_text())
        self.assertEqual(stats['Total_Sequences'], 0)
        self.assertEqual(stats['Public_DB_Provenance']['Dfam']['dropped_unknown_class'], 2)
        self.assertEqual(stats['Public_DB_Provenance']['Dfam']['uncurated_sent_to_diagnosis'], 0)
        self.assertEqual((output / '03.merge_db/step1_combined_raw.fa').read_text(), '')
        html = (report / 'evaluation_report.html').read_text()
        self.assertIn('"Dfam": {"1_Confidence_Index"', html)
        self.assertIn('No retained families were available for diagnosis.', html)

    def test_repbase_only_generates_public_report_without_diagnostic_scores(self):
        module = self.load_main()
        source = self.base / 'synthetic_repbase.fa'
        source.write_text(
            '>SyntheticGypsy\tGypsy\tSynthetic species\nACGT\n'
            '>SyntheticUnknown\tUnknown\tSynthetic species\nacgtacgt\n'
        )
        output = self.base / 'repbase_only'
        args = module.setup_parsers().parse_args([
            'evaluate',
            '--repbase', str(source),
            '-o', str(output),
        ])
        with patch.object(module, 'DfamDatabase') as database, \
             patch('modules.rating_module.evaluator.run_tesorter') as runner:
            module.run_evaluate(args)
        database.assert_not_called()
        runner.assert_not_called()
        report = output / '04.report'
        self.assertEqual(json.loads((report / 'evaluation_report.json').read_text()), {})
        stats = json.loads((report / 'merge_stats.json').read_text())
        self.assertEqual(stats['Public_DB'], {'Repbase': 2, 'Dfam': 0})
        self.assertEqual(stats['Total_Sequences'], 2)
        self.assertNotIn('Diagnosed_DB', stats)
        records = fasta_records(output / '03.merge_db/step1_combined_raw.fa')
        self.assertEqual(records, [
            ['Repbase_SyntheticGypsy#LTR/Gypsy', 'ACGT'],
            ['Repbase_SyntheticUnknown#Unknown', 'acgtacgt'],
        ])
        html = (report / 'evaluation_report.html').read_text()
        self.assertIn('"Repbase": 2', html)
        self.assertIn('No families were diagnosed in this run.', html)
        self.assertIn('Confidence scores and repair tags were not calculated.', html)

    def test_evaluate_without_any_input_fails_before_creating_output(self):
        module = self.load_main()
        output = self.base / 'no_inputs'
        args = module.setup_parsers().parse_args(['evaluate', '-o', str(output)])
        with self.assertRaisesRegex(ValueError, 'At least one input'):
            module.run_evaluate(args)
        self.assertFalse(output.exists())

    def test_dfam_only_skip_bypasses_tesorter_and_keeps_public_counts(self):
        output, calls = self.run_fake_main(skip=True)
        self.assertEqual(calls, 0)
        stats = json.loads((output/'04.report/merge_stats.json').read_text())
        self.assertEqual(stats['Public_DB']['Dfam'], 9)
        self.assertEqual(stats['Total_Sequences'], 9)
        self.assertEqual(sum(stats.get('Diagnosed_DB', {}).get('Dfam', {}).values()), 0)


    def test_reusing_output_directory_with_skip_clears_stale_diagnostic_report(self):
        first, calls = self.run_fake_main()
        self.assertEqual(calls, 1)
        metrics_path = first/'04.report/evaluation_report.json'
        self.assertIn('Dfam', json.loads(metrics_path.read_text()))
        second, calls = self.run_fake_main(skip=True)
        self.assertEqual(first, second)
        self.assertEqual(calls, 0)
        self.assertNotIn('Dfam', json.loads(metrics_path.read_text()))
        html = (second/'04.report/evaluation_report.html').read_text()
        self.assertNotIn('"Dfam": {"1_Confidence_Index"', html)
        combined = second/'03.merge_db/step1_combined_raw.fa'
        self.assertFalse(any(h.startswith('Dfam_Confirmed_') for h, seq in fasta_records(combined)))

    def write_diagnosed_family(self, name, buffer_first=False, public=False):
        parent = ('Dfam_Confirmed_DR000000001#LTR/Gypsy', 'acgt' * 5)
        buffers = [
            ('Dfam_Confirmed_DR000000001_buffer_full#buffer', 'acgt' * 5),
            ('Dfam_Confirmed_DR000000001_buffer_2_5#buffer', 'cgta'),
        ]
        records = buffers + [parent] if buffer_first else [parent] + buffers
        if public:
            records += [
                ('Dfam_DF000000001#LTR/Gypsy', 'acgt' * 5),
                ('Dfam_DF000000001#buffer', 'acgt' * 5),
            ]
        path = self.base/name
        path.write_text(''.join(f'>{header}\n{sequence}\n' for header, sequence in records))
        return path

    def test_build_class_filter_removes_diagnostic_children_and_preserves_legacy_buffer(self):
        source = self.write_diagnosed_family('class_input.fa', public=True)
        output = self.base/'class_filtered.fa'
        filtering = LibraryFilter(str(source), str(output), self.dictionary, filter_db='Dfam:LTR')
        filtering.run()
        records = fasta_records(output)
        self.assertEqual([header for header, sequence in records], ['Dfam_DF000000001#buffer'])
        self.assertEqual(filtering.stats['Filtered_by_Parent'], 2)
        self.assertEqual(filtering.stats['Passed'], 1)

    def test_build_parent_length_filter_removes_both_diagnostic_buffers(self):
        source = self.write_diagnosed_family('length_input.fa')
        output = self.base/'length_filtered.fa'
        filtering = LibraryFilter(str(source), str(output), self.dictionary, filter_length='Dfam:LTR:max:10')
        filtering.run()
        self.assertEqual(fasta_records(output), [])
        self.assertEqual(filtering.stats['Filtered_by_Parent'], 2)
        self.assertEqual(filtering.stats['Filtered_by_Length'], 1)

    def test_build_parent_dependency_is_independent_of_fasta_order(self):
        source = self.write_diagnosed_family('reverse_input.fa', buffer_first=True)
        output = self.base/'reverse_filtered.fa'
        filtering = LibraryFilter(str(source), str(output), self.dictionary, filter_db='Dfam:LTR')
        filtering.run()
        self.assertEqual(fasta_records(output), [])
        self.assertEqual(filtering.stats['Filtered_by_Parent'], 2)

    def test_build_rejects_orphan_or_inconsistently_tagged_diagnostic_buffers(self):
        cases = {
            'orphan': [('Dfam_Confirmed_DR000000001_buffer_full#buffer', 'acgt')],
            'tag_mismatch': [
                ('Dfam_Confirmed_DR000000001#LTR/Gypsy', 'acgt'),
                ('Dfam_Unverified_DR000000001_buffer_full#buffer', 'acgt'),
            ],
        }
        for name, records in cases.items():
            with self.subTest(name=name):
                source = self.base/f'{name}.fa'
                source.write_text(''.join(f'>{header}\n{sequence}\n' for header, sequence in records))
                with self.assertRaises(ValueError):
                    LibraryFilter(str(source), str(self.base/f'{name}_out.fa'), self.dictionary).run()

    def test_build_tag_filter_parses_only_genuine_diagnosed_dfam_headers(self):
        module = LibraryFilter(str(self.base/'unused'), str(self.base/'unusedout'), self.dictionary)
        for header in (
            '>Dfam_Confirmed_DR000000001#LTR/Gypsy',
            '>Dfam_Confirmed_DR000000001_buffer_full#buffer',
            '>Dfam_Confirmed_DR000000001_buffer_2_5#buffer',
        ):
            source, tag, kind = module._parse_header(header)
            self.assertEqual((source, tag), ('Dfam', 'Confirmed'))
        for header in (
            '>Dfam_DF000000001#LINE/L1',
            '>Dfam_Confirmed_not_an_accession#LINE/L1',
            '>Dfam_Confirmed_DF000000001#LINE/L1',
            '>Dfam_Confirmed_DR000000001_extra#LINE/L1',
        ):
            self.assertIsNone(module._parse_header(header)[1])


if __name__ == '__main__':
    unittest.main()
