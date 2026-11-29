"""Synthetic FamDB compatibility tests; TMPDIR must name an approved directory."""
import sys
sys.dont_write_bytecode = True

import importlib.util
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

import h5py

from modules.rating_module.dfam_database import DfamDatabase
from modules.rating_module.dfam_fetcher import DfamFetcher


class DfamDatabaseTests(unittest.TestCase):
    def setUp(self):
        base = os.environ.get("TMPDIR")
        if not base or not Path(base).is_dir():
            raise RuntimeError("Set TMPDIR to an existing approved project directory")
        self.tmp = tempfile.TemporaryDirectory(prefix="famdb_test_", dir=base)
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)

    def make_database(self, major, missing=(), dirname=None):
        release = "3.9" if major == 2 else "4.0"
        prefix = "dfam39_full" if major == 2 else "dfam40"
        directory = self.base / (dirname or ("v2" if major == 2 else "v3"))
        directory.mkdir()
        if major == 2:
            keys = [str(i) for i in range(5)]
        else:
            keys = ["0", "cc.0", "cc.1", "cc.2", "uc.0", "uc.1", "uc.2", "uc.3"]
        def filename(key):
            if major == 2:
                return f"{prefix}.{key}.h5"
            if key == "0":
                return f"{prefix}.0.h5"
            component, part = key.split(".")
            curation = "curated" if component == "cc" else "uncurated"
            return f"{prefix}.{curation}.consensus.{part}.h5"
        file_map = {}
        for key in keys:
            # Dfam39's internal historical names differ from downloaded names.
            recorded = f"dfam3.9.{key}.h5" if major == 2 else filename(key)
            file_map[key] = {
                "T_root": 1,
                "filename": recorded,
                "F_roots": [1],
                "T_root_name": "root",
                "F_roots_names": [],
            }
        info = {
            "meta": {"uuid": "fixture-uuid", "db_version": release, "db_date": "2026-01-01"},
            "file_map": file_map,
        }
        # V3 unrelated partitions are deliberately absent despite being indexed.
        omitted = set(missing) | ({"cc.2", "uc.3"} if major == 3 else set())
        for key in keys:
            if key in omitted:
                continue
            with h5py.File(directory / filename(key), "w") as f:
                f.attrs["famdb_version"] = f"{major}.0.0"
                f.attrs["db_name"] = "Dfam"
                f.attrs["db_version"] = release
                f.attrs["db_date"] = "2026-01-01"
                f.attrs["root"] = key == "0"
                f.attrs["partition_num"] = int(key) if major == 2 else key
                f.attrs["file_info"] = json.dumps(info)
                if major == 3 and key != "0":
                    f.attrs["component_type"] = key.split(".")[0]
                if major == 2 or key == "0":
                    f.require_group("Lookup/ByTaxon")
                if key == "0":
                    taxonomy = f.create_group("Taxonomy")
                    parents = {1: None, 10: 1, 20: 10, 30: 20, 40: 1}
                    children = {1: [10, 40], 10: [20], 20: [30], 30: [], 40: []}
                    for tax, parent in parents.items():
                        node = taxonomy.create_group(str(tax))
                        node.create_dataset("Val_Children", data=children[tax], dtype="i8")
                        node.create_dataset("Children", data=children[tax], dtype="i8")
                        if parent:
                            node.create_dataset("Val_Parent", data=[parent], dtype="i8")
                            node.create_dataset("Parent", data=[parent], dtype="i8")
                        if major == 2:
                            node.create_dataset("Partition", data=[{1: 0, 10: 1, 20: 2, 30: 3, 40: 4}[tax]], dtype="i8")
                    if major == 3:
                        cache = {
                            "1": {"cc": 0, "uc": 0, "ch": None, "uh": None},
                            "10": {"cc": 0, "uc": 1, "ch": None, "uh": None},
                            "20": {"cc": 0, "uc": 1, "ch": None, "uh": None},
                            "30": {"cc": 1, "uc": 2, "ch": None, "uh": None},
                            "40": {"cc": 2, "uc": 3, "ch": None, "uh": None},
                        }
                        f.create_dataset("PartitionCache", data=json.dumps(cache).encode())
        return directory

    def root(self, directory):
        for p in directory.glob("*.h5"):
            with h5py.File(p, "r") as f:
                if bool(f.attrs.get("root", False)):
                    return p
        self.fail("Fixture has no root")

    def mutate_info(self, file, mutate):
        with h5py.File(file, "r+") as f:
            info = json.loads(f.attrs["file_info"])
            mutate(info)
            f.attrs["file_info"] = json.dumps(info)

    def add_indexed_family(self, directory, major, tax_id, accession, consensus):
        tax_id = str(tax_id)
        root_path = self.root(directory)
        with h5py.File(root_path, "r") as root:
            if major == 2:
                number = int(root[f"Taxonomy/{tax_id}/Partition"][0])
                family_file = directory / f"dfam39_full.{number}.h5"
            else:
                cache = json.loads(root["PartitionCache"][()])
                component = "uc" if accession.startswith("DR") else "cc"
                number = cache[tax_id][component]
                curation = "uncurated" if component == "uc" else "curated"
                family_file = directory / f"dfam40.{curation}.consensus.{number}.h5"
        if accession.startswith(("DF", "DR")):
            path = f"Families/{accession[:2]}/{accession[2:4]}/{accession[4:6]}/{accession[6:8]}/{accession}"
        else:
            path = f"Families/Aux/{accession[:2].lower()}/{accession}"
        with h5py.File(family_file, "r+") as handle:
            dataset = handle.create_dataset(path, data=[])
            dataset.attrs["accession"] = accession
            if consensus is not None:
                dataset.attrs["consensus"] = consensus
            if major == 2:
                group = handle.require_group(f"Lookup/ByTaxon/{tax_id}")
                group[accession] = h5py.SoftLink("/" + path)
        if major == 3:
            with h5py.File(root_path, "r+") as root:
                group = root.require_group(f"Lookup/ByTaxon/{tax_id}")
                previous = list(group["accessions"].asstr()[()]) if "accessions" in group else []
                if "accessions" in group:
                    del group["accessions"]
                group.create_dataset("accessions", data=previous + [accession], dtype=h5py.string_dtype())
        return family_file, path

    def test_consensus_probe_honors_curation_and_ancestor_descendant_scope(self):
        for major in (2, 3):
            with self.subTest(major=major):
                directory = self.make_database(major)
                self.add_indexed_family(directory, major, "10", "DF000000001", "ACGT")
                db = DfamDatabase(directory)
                self.assertTrue(db.has_consensus_families("20", "curated"))
                self.assertFalse(db.has_consensus_families("20", "uncurated"))
                self.assertTrue(db.has_consensus_families("20", "all"))
                self.add_indexed_family(directory, major, "30", "DR000000001", "TGCA")
                self.assertTrue(db.has_consensus_families("20", "uncurated"))

    def test_consensus_probe_auxiliary_records_are_curated(self):
        for major in (2, 3):
            with self.subTest(major=major):
                directory = self.make_database(major)
                self.add_indexed_family(directory, major, "1", "IS1", "ACGT")
                db = DfamDatabase(directory)
                self.assertTrue(db.has_consensus_families("20", "curated"))
                self.assertFalse(db.has_consensus_families("20", "uncurated"))
                self.assertTrue(db.has_consensus_families("20", "all"))

    def test_consensus_probe_returns_false_for_empty_or_metadata_only_families(self):
        for major in (2, 3):
            with self.subTest(major=major):
                directory = self.make_database(major)
                db = DfamDatabase(directory)
                self.assertFalse(db.has_consensus_families("20", "all"))
                self.add_indexed_family(directory, major, "30", "DR000000001", None)
                self.assertFalse(db.has_consensus_families("20", "uncurated"))
                self.assertFalse(db.has_consensus_families("20", "all"))

    def test_consensus_probe_rejects_broken_family_indexes(self):
        for major in (2, 3):
            with self.subTest(major=major):
                directory = self.make_database(major)
                family_file, path = self.add_indexed_family(
                    directory, major, "20", "DR000000001", "ACGT"
                )
                with h5py.File(family_file, "r+") as handle:
                    del handle[path]
                with self.assertRaises(ValueError):
                    DfamDatabase(directory).has_consensus_families("20", "uncurated")

    def test_consensus_probe_rejects_missing_required_partitions(self):
        for major, missing in ((2, "3"), (3, "uc.2")):
            with self.subTest(major=major):
                db = DfamDatabase(self.make_database(major, missing={missing}))
                with self.assertRaises(ValueError):
                    db.has_consensus_families("20", "uncurated")

    def test_v2_uses_metadata_under_misleading_directory_name(self):
        directory = self.make_database(2, dirname="Dfam40")
        db = DfamDatabase(directory)
        self.assertEqual(db.format_version, "2.0.0")
        self.assertEqual(db.db_version, "3.9")
        self.assertEqual(db.reader_version, "2.0.5")
        self.assertEqual(Path(db.reader_path).parent.name, "famdb")
        self.assertEqual(db.directory, str(directory.absolute()))
        self.assertEqual(db.validate_taxon("20", "all"), ["0", "1", "2", "3"])

    def test_v3_component_zero_is_not_the_root(self):
        directory = self.make_database(3, dirname="Dfam39")
        db = DfamDatabase(directory)
        self.assertEqual(db.format_version, "3.0.0")
        self.assertEqual(db.db_version, "4.0")
        self.assertEqual(db.reader_version, "3.0.0")
        self.assertEqual(Path(db.reader_path).parent.name, "famdb_v3")
        self.assertEqual(Path(db.root_file), directory / "dfam40.0.h5")

    def test_v3_curation_selects_only_requested_consensus_components(self):
        db = DfamDatabase(self.make_database(3))
        self.assertEqual(db.validate_taxon("20", "curated"), ["0", "cc.0", "cc.1"])
        self.assertEqual(db.validate_taxon("20", "uncurated"), ["0", "uc.0", "uc.1", "uc.2"])
        self.assertEqual(db.validate_taxon("20", "all"), ["0", "cc.0", "cc.1", "uc.0", "uc.1", "uc.2"])

    def test_missing_uncurated_does_not_block_curated(self):
        db = DfamDatabase(self.make_database(3, missing={"uc.0", "uc.1", "uc.2"}))
        self.assertEqual(db.validate_taxon("20", "curated"), ["0", "cc.0", "cc.1"])
        with self.assertRaises(ValueError):
            db.validate_taxon("20", "uncurated")

    def test_missing_curated_does_not_block_uncurated(self):
        db = DfamDatabase(self.make_database(3, missing={"cc.0", "cc.1"}))
        self.assertEqual(db.validate_taxon("20", "uncurated"), ["0", "uc.0", "uc.1", "uc.2"])
        with self.assertRaises(ValueError):
            db.validate_taxon("20", "all")

    def test_missing_descendant_partition_is_rejected(self):
        for major, missing in ((2, "3"), (3, "uc.2")):
            with self.subTest(major=major):
                db = DfamDatabase(self.make_database(major, missing={missing}))
                with self.assertRaises(ValueError):
                    db.validate_taxon("20", "all")

    def test_missing_ancestor_partition_is_rejected(self):
        for major, missing in ((2, "1"), (3, "uc.0")):
            with self.subTest(major=major):
                db = DfamDatabase(self.make_database(major, missing={missing}))
                with self.assertRaises(ValueError):
                    db.validate_taxon("20", "all")

    def test_unrelated_missing_partition_is_ignored(self):
        directory = self.make_database(2, missing={"4"})
        self.assertEqual(DfamDatabase(directory).validate_taxon("20", "curated"), ["0", "1", "2", "3"])

    def test_invalid_tax_id_and_curation_are_rejected(self):
        db = DfamDatabase(self.make_database(3))
        for tax in ("fish", "0", "-1", "99999", "20; echo x", None):
            with self.subTest(tax=tax), self.assertRaises(ValueError):
                db.validate_taxon(tax, "all")
        with self.assertRaises(ValueError):
            db.validate_taxon("20", "invalid")

    def test_missing_cache_entry_is_corrupt_not_no_families(self):
        directory = self.make_database(3)
        with h5py.File(self.root(directory), "r+") as f:
            cache = json.loads(f["PartitionCache"][()])
            del cache["30"]
            del f["PartitionCache"]
            f.create_dataset("PartitionCache", data=json.dumps(cache).encode())
        db = DfamDatabase(directory)
        with self.assertRaises(ValueError):
            db.validate_taxon("20", "all")

    def test_none_component_is_allowed(self):
        directory = self.make_database(3, missing={"cc.1"})
        with h5py.File(self.root(directory), "r+") as f:
            cache = json.loads(f["PartitionCache"][()])
            cache["30"]["cc"] = None
            del f["PartitionCache"]
            f.create_dataset("PartitionCache", data=json.dumps(cache).encode())
        self.assertEqual(DfamDatabase(directory).validate_taxon("20", "curated"), ["0", "cc.0"])

    def test_multiple_roots_are_rejected(self):
        directory = self.make_database(3)
        shutil.copy2(self.root(directory), directory / "other.0.h5")
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_component_files_without_root_are_rejected(self):
        directory = self.make_database(3)
        self.root(directory).unlink()
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_unknown_format_is_rejected(self):
        directory = self.make_database(3)
        for p in directory.glob("*.h5"):
            with h5py.File(p, "r+") as f:
                f.attrs["famdb_version"] = "9.0.0"
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_missing_format_metadata_is_rejected(self):
        directory = self.make_database(3)
        with h5py.File(self.root(directory), "r+") as f:
            del f.attrs["famdb_version"]
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_mixed_format_is_rejected(self):
        directory = self.make_database(2)
        with h5py.File(directory / "dfam39_full.1.h5", "r+") as f:
            f.attrs["famdb_version"] = "3.0.0"
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_mixed_release_is_rejected(self):
        directory = self.make_database(2)
        leaf = directory / "dfam39_full.1.h5"
        self.mutate_info(leaf, lambda info: info["meta"].update(db_version="4.0"))
        with h5py.File(leaf, "r+") as f:
            f.attrs["db_version"] = "4.0"
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_mixed_export_uuid_is_rejected(self):
        directory = self.make_database(3)
        self.mutate_info(directory / "dfam40.curated.consensus.0.h5", lambda info: info["meta"].update(uuid="other-run"))
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_inconsistent_file_map_is_rejected(self):
        directory = self.make_database(3)
        self.mutate_info(directory / "dfam40.curated.consensus.0.h5", lambda info: info["file_map"].pop("uc.1"))
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_incompatible_file_name_is_rejected(self):
        directory = self.make_database(3)
        root = self.root(directory)
        root.rename(directory / "root.h5")
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_partition_metadata_and_filename_must_agree(self):
        directory = self.make_database(2)
        with h5py.File(directory / "dfam39_full.1.h5", "r+") as f:
            f.attrs["partition_num"] = 9
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_duplicate_partition_is_rejected(self):
        directory = self.make_database(2)
        shutil.copy2(directory / "dfam39_full.1.h5", directory / "other.1.h5")
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_non_hdf5_input_is_rejected(self):
        directory = self.make_database(2)
        (directory / "broken.9.h5").write_text("not an HDF5 file")
        with self.assertRaises(ValueError):
            DfamDatabase(directory)

    def test_database_path_must_be_a_directory(self):
        with self.assertRaises(ValueError):
            DfamDatabase(self.base / "absent")
        file = self.base / "file.h5"
        file.write_text("not a directory")
        with self.assertRaises(ValueError):
            DfamDatabase(file)

    def test_empty_directory_is_rejected(self):
        empty = self.base / "empty"
        empty.mkdir()
        with self.assertRaises(ValueError):
            DfamDatabase(empty)

    def test_export_argv_preserves_spaces_and_shell_characters(self):
        directory = self.make_database(3, dirname="Dfam folder; harmless")
        db = DfamDatabase(directory)
        for curation, flag in (("curated", "--curated"), ("uncurated", "--uncurated"), ("all", None)):
            with self.subTest(curation=curation):
                command = db.export_command("20", curation)
                self.assertIsInstance(command, list)
                self.assertEqual(command[command.index("-i") + 1], str(directory))
                self.assertIn(db.reader_path, command)
                self.assertIn("-B", command)
                self.assertEqual(command[command.index("-f") + 1], "embl")
                self.assertIn("families", command)
                self.assertIn("-a", command)
                self.assertIn("-d", command)
                self.assertEqual(command[-1], "20")
                if flag:
                    self.assertIn(flag, command)
                else:
                    self.assertNotIn("--curated", command)
                    self.assertNotIn("--uncurated", command)

    def test_provenance_is_json_serializable(self):
        db = DfamDatabase(self.make_database(3))
        encoded = json.dumps(db.provenance, ensure_ascii=False)
        self.assertIn("4.0", encoded)
        self.assertIn("3.0.0", encoded)
        self.assertIn(str(self.base), encoded)


    def test_fetcher_rejects_missing_partitions_before_creating_output(self):
        directory = self.make_database(3, missing={"uc.2"})
        output = self.base / "fetcher output"
        with self.assertRaises(ValueError):
            DfamFetcher(directory, "20", None, output, object(), curation="all")
        self.assertFalse(output.exists())

    def test_main_rejects_missing_partitions_before_creating_output(self):
        directory = self.make_database(3, missing={"uc.2"})
        output = self.base / "main output"
        root = Path(__file__).resolve().parents[1]
        spec = importlib.util.spec_from_file_location("rlb_test_main", root / "RepLibBuilder.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        args = SimpleNamespace(dfam_db=str(directory), tax_id="20", dfam_curation="all", out_dir=str(output))
        with self.assertRaises(ValueError):
            module.run_evaluate(args)
        self.assertFalse(output.exists())

    def test_main_rejects_missing_tax_id_before_creating_output(self):
        directory = self.make_database(3)
        output = self.base / "main output"
        root = Path(__file__).resolve().parents[1]
        spec = importlib.util.spec_from_file_location("rlb_test_main", root / "RepLibBuilder.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        args = SimpleNamespace(dfam_db=str(directory), tax_id=None, dfam_curation="all", out_dir=str(output))
        with self.assertRaises(ValueError):
            module.run_evaluate(args)
        self.assertFalse(output.exists())

    def test_fetcher_export_uses_argv_and_preserves_paths(self):
        directory = self.make_database(3, dirname="Dfam folder; harmless")
        output = self.base / "output folder; harmless"
        dictionary = SimpleNamespace(normalize=lambda source, label: ("LTR", "Gypsy"))
        fetcher = DfamFetcher(directory, "20", None, output, dictionary, curation="all")
        calls = []
        def export(command, **kwargs):
            calls.append((command, kwargs))
            kwargs["stdout"].write("ID   Demo;\nCC   Type: LTR\nCC   SubType: Gypsy\nSQ   Sequence 4 BP;\n     acgt 4\n//\n")
            return SimpleNamespace(returncode=0, stderr="")
        with patch("modules.rating_module.dfam_fetcher.subprocess.run", side_effect=export):
            result = fetcher.run()
        self.assertEqual(len(calls), 1)
        command, options = calls[0]
        self.assertIsInstance(command, list)
        self.assertEqual(command[command.index("-i") + 1], str(directory))
        self.assertFalse(options.get("shell", False))
        self.assertEqual(Path(result), output / "Dfam_taxID_20_clean.fa")
        self.assertIn(">Dfam_Demo#LTR/Gypsy", Path(result).read_text())
        self.assertIn("acgt", Path(result).read_text())
        self.assertEqual(fetcher.n_records, 1)

    def test_zero_exit_traceback_is_rejected_before_conversion(self):
        directory = self.make_database(3)
        output = self.base / "fetcher output"
        fetcher = DfamFetcher(directory, "20", None, output, object(), curation="all")
        proc = SimpleNamespace(returncode=0, stderr="Traceback (most recent call last):\nValueError: synthetic\n")
        with patch("modules.rating_module.dfam_fetcher.subprocess.run", return_value=proc), \
             patch.object(fetcher, "_embl_to_fasta") as convert:
            with self.assertRaises(ValueError):
                fetcher.run()
            convert.assert_not_called()
        self.assertFalse(Path(fetcher.output_fasta).exists())

    def test_zero_exit_missing_component_warning_is_rejected(self):
        directory = self.make_database(3)
        output = self.base / "fetcher output"
        fetcher = DfamFetcher(directory, "20", None, output, object(), curation="all")
        warning = "WARNING: DR000000001 found in index but missing from all loaded component files\n"
        proc = SimpleNamespace(returncode=0, stderr=warning)
        with patch("modules.rating_module.dfam_fetcher.subprocess.run", return_value=proc), \
             patch.object(fetcher, "_embl_to_fasta") as convert:
            with self.assertRaises(ValueError):
                fetcher.run()
            convert.assert_not_called()
        self.assertFalse(Path(fetcher.output_fasta).exists())

if __name__ == "__main__":
    unittest.main()
