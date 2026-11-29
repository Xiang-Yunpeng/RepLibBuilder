"""Read-only FamDB format selection and consensus partition validation."""

from contextlib import ExitStack
import json
import os
from pathlib import Path
import re
import sys


class DfamDatabase:
    READERS = {"2.0.0": ("famdb", "2.0.5"), "3.0.0": ("famdb_v3", "3.0.0")}
    COMPONENTS = {"curated": ("cc",), "uncurated": ("uc",), "all": ("cc", "uc")}

    def __init__(self, directory):
        # Keep h5py optional for runs that do not use Dfam.
        try:
            import h5py
        except ImportError as exc:
            raise ValueError("Reading Dfam metadata requires h5py in the current Python environment.") from exc
        self._h5py = h5py
        path = Path(directory).expanduser().absolute()
        if not path.is_dir():
            raise ValueError(f"--dfam_db must be a directory of unpacked FamDB .h5 files: {path}")
        self.directory = str(path)
        files = sorted(path.glob("*.h5"))
        if not files:
            raise ValueError(f"No unpacked FamDB .h5 files found in {path}")
        entries = []
        for filename in files:
            try:
                with h5py.File(filename, "r") as handle:
                    attrs = handle.attrs
                    info = json.loads(self._text(attrs["file_info"]))
                    root_flag = self._text(attrs["root"]).lower()
                    if root_flag not in ("true", "false", "1", "0"):
                        raise ValueError("invalid root attribute")
                    row = {
                        "path": str(filename),
                        "root": root_flag in ("true", "1"),
                        "partition": self._text(attrs["partition_num"]),
                        "format": self._text(attrs["famdb_version"]),
                        "release": self._text(attrs["db_version"]),
                        "date": self._text(attrs["db_date"]),
                        "info": info,
                    }
                    meta = info["meta"]
                    if not meta["uuid"] or not isinstance(info["file_map"], dict):
                        raise ValueError("missing export identity or file map")
                    if str(meta["db_version"]) != row["release"] or str(meta["db_date"]) != row["date"]:
                        raise ValueError("inconsistent release metadata")
                    entries.append(row)
            except (OSError, KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"Invalid FamDB metadata in {filename}: {exc}") from exc
        roots = [row for row in entries if row["root"]]
        if len(roots) != 1:
            raise ValueError(f"Expected exactly one FamDB root (root=True); found {len(roots)} in {path}")
        root = roots[0]
        self.root_file = root["path"]
        self.format_version = root["format"]
        self.db_version = root["release"]
        if self.format_version not in self.READERS:
            raise ValueError(f"Unsupported FamDB format {self.format_version!r}; supported formats: 2.0.0, 3.0.0")
        module, self.reader_version = self.READERS[self.format_version]
        self.reader_path = str(Path(__file__).resolve().parents[1] / module / "famdb.py")
        if not Path(self.reader_path).is_file():
            raise ValueError(f"Bundled FamDB reader is missing: {self.reader_path}")
        match = re.fullmatch(r"(.+)\.0\.h5", Path(self.root_file).name)
        if not match or root["partition"] != "0":
            raise ValueError("FamDB root must have partition_num=0 and a <prefix>.0.h5 filename")
        self._prefix = match.group(1)
        if self.format_version == "3.0.0" and re.fullmatch(r".+\.(curated|uncurated)\.(consensus|hmm)", self._prefix):
            raise ValueError("FamDB root filename must not look like a component filename")
        self._file_map = root["info"]["file_map"]
        self._files = {}
        for row in entries:
            if (row["format"], row["release"], row["info"]) != (root["format"], root["release"], root["info"]):
                raise ValueError(f"Mixed FamDB formats, releases or partitioning exports: {row['path']}")
            key = row["partition"]
            if key not in self._file_map:
                raise ValueError(f"Partition {key} is absent from the root file map: {row['path']}")
            if key in self._files:
                raise ValueError(f"Duplicate FamDB partition {key}: {row['path']}")
            expected = self._filename(key)
            if Path(row["path"]).name != expected:
                raise ValueError(f"FamDB reader requires filename {expected!r}, found {Path(row['path']).name!r}")
            self._files[key] = row["path"]

    @staticmethod
    def _text(value):
        return value.decode("utf-8") if isinstance(value, bytes) else str(value)

    def _filename(self, key):
        if key == "0" or (self.format_version == "2.0.0" and re.fullmatch(r"[0-9]+", key)):
            return f"{self._prefix}.{key}.h5"
        match = re.fullmatch(r"(cc|ch|uc|uh)\.([0-9]+)", key)
        if self.format_version != "3.0.0" or not match:
            raise ValueError(f"Invalid FamDB partition identifier: {key!r}")
        component, number = match.groups()
        curation = "curated" if component[0] == "c" else "uncurated"
        model = "consensus" if component[1] == "c" else "hmm"
        return f"{self._prefix}.{curation}.{model}.{number}.h5"

    def _selected_taxa(self, nodes, tax_id):
        if tax_id not in nodes:
            raise ValueError(f"TaxID {tax_id} is not present in Dfam {self.db_version}")
        # Match families -a -d without visiting the ancestors' other descendants.
        selected = set()
        pending = [tax_id]
        while pending:
            current = pending.pop()
            if current in selected:
                raise ValueError(f"Repeated node in FamDB descendant tree: {current}")
            selected.add(current)
            pending.extend(str(int(x)) for x in nodes[current]["Val_Children"][:])
        current = tax_id
        while "Val_Parent" in nodes[current]:
            current = str(int(nodes[current]["Val_Parent"][0]))
            if current in selected:
                raise ValueError(f"Cycle in FamDB ancestor tree: {current}")
            selected.add(current)
        return selected

    def has_consensus_families(self, tax_id, curation):
        """Confirm whether a requested lineage has any exportable consensus.

        This is an independent check for an empty upstream EMBL export. Broken
        indexes remain errors; an absent consensus attribute is metadata-only.
        """
        required = self.validate_taxon(tax_id, curation)
        tax_id = str(tax_id)

        def matches(accession):
            uncurated = re.fullmatch(r"DR[0-9]{9}", accession) is not None
            return (curation == "all" or
                    uncurated == (curation == "uncurated"))

        try:
            with ExitStack() as stack:
                files = {
                    key: stack.enter_context(self._h5py.File(self._files[key], "r"))
                    for key in required
                }
                root = files["0"]
                selected = self._selected_taxa(root["Taxonomy"], tax_id)
                if self.format_version == "2.0.0":
                    for node in selected:
                        key = str(int(root[f"Taxonomy/{node}/Partition"][0]))
                        indexes = files[key]["Lookup/ByTaxon"]
                        group = indexes.get(node)
                        if group is None:
                            continue
                        for accession in group:
                            if matches(accession) and group[accession].attrs.get("consensus") is not None:
                                return True
                else:
                    indexes = root["Lookup/ByTaxon"]
                    accessions = set()
                    for node in selected:
                        group = indexes.get(node)
                        if group is None:
                            continue
                        values = (group["accessions"].asstr()[()]
                                  if "accessions" in group else group.keys())
                        accessions.update(self._text(value) for value in values)
                    for accession in accessions:
                        if not matches(accession):
                            continue
                        match = re.fullmatch(
                            r"(D[FR])([0-9]{2})([0-9]{2})([0-9]{2})[0-9]{3,6}",
                            accession
                        )
                        suffix = "/".join(match.groups()) if match else "Aux/" + accession[:2].lower()
                        path = f"Families/{suffix}/{accession}"
                        entries = [files[key][path] for key in required
                                   if key != "0" and path in files[key]]
                        if not entries:
                            raise ValueError(f"Indexed family has no consensus component record: {accession}")
                        if any(entry.attrs.get("consensus") is not None for entry in entries):
                            return True
        except (OSError, KeyError, IndexError, TypeError, AttributeError) as exc:
            raise ValueError(f"Invalid FamDB family index for TaxID {tax_id}: {exc}") from exc
        return False

    def validate_taxon(self, tax_id, curation):
        if curation not in self.COMPONENTS:
            raise ValueError(f"Invalid Dfam curation mode: {curation!r}")
        tax_id = str(tax_id)
        if not re.fullmatch(r"[1-9][0-9]*", tax_id):
            raise ValueError(f"--tax_id must be a positive NCBI Taxonomy ID: {tax_id!r}")
        required = {"0"}
        try:
            with self._h5py.File(self.root_file, "r") as handle:
                nodes = handle["Taxonomy"]
                selected = self._selected_taxa(nodes, tax_id)
                if self.format_version == "2.0.0":
                    required.update(str(int(nodes[t]["Partition"][0])) for t in selected)
                else:
                    cache = json.loads(self._text(handle["PartitionCache"][()]))
                    for taxon in selected:
                        for component in self.COMPONENTS[curation]:
                            number = cache[taxon][component]
                            if number is not None:
                                if isinstance(number, bool) or not isinstance(number, int) or number < 0:
                                    raise ValueError(f"Invalid {component} partition for TaxID {taxon}")
                                required.add(f"{component}.{number}")
        except (OSError, KeyError, IndexError, TypeError) as exc:
            raise ValueError(f"Invalid taxonomy/partition metadata in {self.root_file}: {exc}") from exc
        unknown = required - self._file_map.keys()
        if unknown:
            raise ValueError(f"Required partitions absent from FamDB file map: {', '.join(sorted(unknown))}")
        missing = required - self._files.keys()
        if missing:
            names = ", ".join(self._filename(key) for key in sorted(missing))
            raise ValueError(f"Missing FamDB consensus partitions for TaxID {tax_id} ({curation}, ancestors and descendants): {names}. Add files from the same database export to {self.directory}.")
        return sorted(required)

    @property
    def provenance(self):
        return {
            "database_path": self.directory,
            "db_version": self.db_version,
            "famdb_format_version": self.format_version,
            "famdb_reader_version": self.reader_version,
            "famdb_reader_path": self.reader_path,
            "root_file": self.root_file,
        }

    def export_command(self, tax_id, curation):
        if curation not in self.COMPONENTS:
            raise ValueError(f"Invalid Dfam curation mode: {curation!r}")
        command = [sys.executable, "-B", self.reader_path, "-i", self.directory,
                   "families", "-f", "embl"]
        if curation != "all":
            command.append(f"--{curation}")
        return command + ["-a", "-d", str(tax_id)]
