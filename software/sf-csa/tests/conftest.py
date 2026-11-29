"""Fixtures for the SF-CSA tests."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest


def _sha(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


SEQUENCE = "MKVLAAGIVGLTTHAADQPRSTWY"


@pytest.fixture
def campaign(tmp_path: Path) -> Path:
    """A complete, minimal campaign on disk, with no real organism in it.

    Everything the manifest builder touches is present: a sequence ledger, a
    decision ledger, a FASTA whose digest matches the ledger, a structure, and a
    stand-in structure database with a version file.
    """
    root = tmp_path / "campaign"
    (root / "results").mkdir(parents=True)
    (root / "proteomes").mkdir()
    (root / "db").mkdir()

    (root / "proteomes" / "example.faa").write_text(
        f">sp|EX0001|EXAMPLE_ORG\n{SEQUENCE}\n", encoding="utf-8"
    )
    (root / "results" / "SEQUENCE_MANIFEST.tsv").write_text(
        "accession\tsource_file\tsequence_sha256\n"
        f"EX0001\tproteomes/example.faa\t{_sha(SEQUENCE)}\n",
        encoding="utf-8",
    )
    (root / "results" / "SELECTION_LEDGER.tsv").write_text(
        "primary_accession\tdecision_status\nEX0001\tSELECTED\n", encoding="utf-8"
    )
    (root / "results" / "EX0001.pdb").write_text(
        "ATOM      1  CA  MET A   1       0.000   0.000   0.000  1.00 50.00           C\nEND\n",
        encoding="utf-8",
    )
    (root / "results" / "orient_manifest.json").write_text("{}\n", encoding="utf-8")

    database = root / "db" / "structdb"
    database.write_text("stand-in structure database\n", encoding="utf-8")
    (root / "db" / "pdb.version").write_text("2026-01-01\nfrozen snapshot\n", encoding="utf-8")

    spec = {
        "schema_version": 1,
        "release_scope": "one synthetic target",
        "root": ".",
        "sequence_manifest": "results/SEQUENCE_MANIFEST.tsv",
        "decision_ledger": "results/SELECTION_LEDGER.tsv",
        "default_orientation_artifact": "results/orient_manifest.json",
        "targets": [
            {
                "accession": "EX0001",
                "common_name": "ExampleProtein",
                "organism": "Examplus fictus",
                "strain": "T1",
                "uniprot_accession": "EX0001",
                "mechanism_group": "example_family",
                "protein_specific_boundary": "architecture does not establish substrate.",
                "structure_path": "results/EX0001.pdb",
                "source_proteome_path": "proteomes/example.faa",
            }
        ],
        "database": {
            "pdb_database": "db/structdb",
            "proteome_globs": ["proteomes/*.faa"],
            "thresholds": {"structure_evalue": "0.01", "same_fold_tm": 0.5},
            # A spec must declare all three tables; the builder refuses otherwise.
            # Synthetic values, so no campaign's biology is in the fixture.
            "mechanism_families": [{"group": "example_family", "pattern": r"example"}],
            "contested_groups": [
                {"group": "example_contested", "reason": "synthetic: contested on purpose"}
            ],
            "divergence_sets": [
                {"groups": ["example_family", "example_other"],
                 "reason": "synthetic: shared framework, differing substrate"}
            ],
        },
    }
    spec_path = root / "campaign.json"
    spec_path.write_text(json.dumps(spec, indent=2) + "\n", encoding="utf-8")
    return spec_path


# --- a complete `run` input, with the external tools stood in ------------------
#
# `run_pipeline` needs Foldseek and DIAMOND. These helpers lay out both manifests
# and every input file at test time and replace the two tools in-process, so a run
# completes offline. They exist to test what the pipeline accepts and records,
# not what the tools would find.

AA1TO3 = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "Q": "GLN", "E": "GLU",
    "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE",
    "P": "PRO", "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}
OTHER_SEQUENCE = "GSHMTTPEQLKA"


def pdb_text(chains: dict[str, str], extra_lines: tuple[str, ...] = ()) -> str:
    """CA-only PDB text, one residue per letter, in fixed columns."""
    lines, serial = [], 1
    for chain, sequence in chains.items():
        for number, letter in enumerate(sequence, 1):
            lines.append(
                f"ATOM  {serial:5d}  CA  {AA1TO3[letter]} {chain:1s}{number:4d}    "
                f"{number * 3.8:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 50.00           C\n"
            )
            serial += 1
    lines.extend(extra_lines)
    lines.append("END\n")
    return "".join(lines)


def hetatm(serial: int, residue: str, chain: str, number: int, element: str) -> str:
    return (
        f"HETATM{serial:5d} {element:<4s} {residue:>3s} {chain:1s}{number:4d}    "
        f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 50.00          {element:>2s}\n"
    )


def write_run_inputs(
    root: Path,
    *,
    chains: dict[str, str] | None = None,
    extra_lines: tuple[str, ...] = (),
    query: dict | None = None,
    drop_query: tuple[str, ...] = (),
    database: dict | None = None,
    drop_database: tuple[str, ...] = (),
) -> tuple[Path, Path]:
    """Write a one-query campaign ready for `run_pipeline`. Returns both manifests."""
    from sf_csa import core

    for folder in ("config", "inputs", "db", "campaign_models", "proteomes"):
        (root / folder).mkdir(parents=True, exist_ok=True)
    (root / "inputs" / "EX0001.faa").write_text(f">EX0001 synthetic\n{SEQUENCE}\n", encoding="utf-8")
    structure = root / "inputs" / "EX0001.pdb"
    structure.write_text(pdb_text(chains or {"A": SEQUENCE}, extra_lines), encoding="utf-8")
    (root / "campaign_models" / "EX0001.pdb").write_text(
        pdb_text({"A": SEQUENCE}), encoding="utf-8"
    )
    (root / "proteomes" / "example.faa").write_text(f">EX0001 synthetic\n{SEQUENCE}\n", encoding="utf-8")
    database_file = root / "db" / "structdb"
    database_file.write_text("stand-in structure database\n", encoding="utf-8")

    record = {
        "accession": "EX0001", "common_name": "ExampleProtein", "organism": "Examplus fictus",
        "strain": "T1", "uniprot_accession": "EX0001", "decision_status": "SELECTED",
        "mechanism_group": "example_family",
        "protein_specific_boundary": "architecture does not establish substrate.",
        "fasta_path": "inputs/EX0001.faa", "sequence_sha256": _sha(SEQUENCE),
        "structure_path": "inputs/EX0001.pdb", "source_proteome_path": "proteomes/example.faa",
        "structure_sha256": core.sha256(structure),
        "structure_class": "exact_predicted_monomer_membrane_oriented", "chain": "A",
        **(query or {}),
    }
    for key in drop_query:
        record.pop(key, None)
    targets = {"schema_version": 1, "path_base": "..", "release_scope": "synthetic", "queries": [record]}

    databases = {
        "schema_version": 1, "path_base": "..", "required_foldseek_version": "10.941cd33",
        "pdb_database": "db/structdb", "pdb_database_version": "synthetic",
        "pdb_database_checksum": core.database_bundle_checksum(database_file),
        "campaign_structure_roots": ["campaign_models"], "proteome_globs": ["proteomes/*.faa"],
        "thresholds": {
            "structure_evalue": "10", "same_fold_tm": 0.5, "whole_architecture_coverage": 0.7,
            "max_structure_hits": 10, "sequence_evalue": "1e-5", "sequence_min_identity": 20,
            "sequence_min_query_coverage": 40, "sequence_max_hits": 10,
            "sequence_hits_per_proteome": 5,
        },
        "mechanism_families": [{"group": "example_family", "pattern": r"example"}],
        "contested_groups": [], "divergence_sets": [],
        "classification_vocabulary": list(core.CLASSIFICATION_VOCABULARY),
        "release_expectations": {"query_count": 1},
        **(database or {}),
    }
    for key in drop_database:
        databases.pop(key, None)

    target_path = root / "config" / "target_manifest.json"
    database_path = root / "config" / "database_manifest.json"
    target_path.write_text(json.dumps(targets, indent=2) + "\n", encoding="utf-8")
    database_path.write_text(json.dumps(databases, indent=2) + "\n", encoding="utf-8")
    return target_path, database_path


@pytest.fixture
def stand_in_tools(monkeypatch) -> dict:
    """Replace Foldseek and DIAMOND in-process; count the structural searches."""
    from sf_csa import core

    calls = {"structure_searches": 0}
    versions = {"foldseek": "10.941cd33", "diamond": "diamond version 2.1.11"}
    monkeypatch.setattr(core, "tool_version", lambda name: versions[name])

    def search(query_pdb, target, out, tmp, max_hits, evalue, exhaustive=False):
        calls["structure_searches"] += 1
        out.write_text("", encoding="utf-8")
        return []

    monkeypatch.setattr(core, "foldseek_search", search)
    monkeypatch.setattr(core, "diamond_search", lambda *args, **kwargs: [])
    return calls


@pytest.fixture
def spec_document(campaign: Path) -> dict:
    return json.loads(campaign.read_text(encoding="utf-8"))


def write_spec(path: Path, document: dict) -> Path:
    path.write_text(json.dumps(document, indent=2) + "\n", encoding="utf-8")
    return path
