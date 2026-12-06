"""Regressions for two workbench review findings.

1. ActState must receive the case's structure under the accession it looks
   up, not under the free-text subject name.
2. Reusing an earlier identical run must make that run the case's current
   result, so snapshot and export follow it.
"""
from __future__ import annotations
import json
from pathlib import Path
import pytest
from yauvi_platform.structural_workbench import StructuralAnalysisStore, AnalysisError
from yauvi_platform.structural_workbench import store as store_module

ROOT = Path(__file__).resolve().parents[3]
ACT = ROOT / "software/activity-state/examples"


def qc_case(tmp_path):
    store = StructuralAnalysisStore(tmp_path)
    store.create("qc", analysis_type="structure_qc", question="What evidence is available?")
    for role, name in [("structure", "model.pdb"), ("provenance", "provenance.json"), ("validation_report", "validation.json")]:
        store.add_file("qc", role=role, path=ROOT / "software/structqc/examples" / name)
    return store


def test_reusing_an_earlier_run_makes_it_current_and_export_ships_it(tmp_path, monkeypatch):
    store = qc_case(tmp_path)
    monkeypatch.setattr(store, "_run_registered", lambda *a, **k: ([], 0))
    first = store.run("qc")
    store.update_parameters("qc", {"chain": "A"})
    second = store.run("qc")
    assert second["run_id"] != first["run_id"]
    store.update_parameters("qc", {})
    again = store.run("qc")
    assert again["run_id"] == first["run_id"]
    snapshot = store.snapshot("qc")
    assert snapshot["analysis"]["latest_run_id"] == first["run_id"]
    assert snapshot["report_matches_case"] is True
    exported = store.export("qc", tmp_path / "out")
    assert exported["run_id"] == first["run_id"]
    shipped = json.loads((tmp_path / "out/RUN_MANIFEST.json").read_text())
    assert first["run_id"] in json.dumps(shipped)


def test_reusing_the_current_run_does_not_add_a_revision(tmp_path, monkeypatch):
    store = qc_case(tmp_path)
    monkeypatch.setattr(store, "_run_registered", lambda *a, **k: ([], 0))
    store.run("qc")
    revision = store.load("qc")["revision"]
    store.run("qc")
    case = store.load("qc")
    assert case["revision"] == revision
    assert case["state"] == "completed"


def write_table(path: Path, accessions: list[str]) -> Path:
    lines = (ACT / "annotations.tsv").read_text().splitlines()
    kept = [lines[0]] + [row for row in lines[1:] if row.split("\t", 1)[0] in accessions]
    path.write_text("\n".join(kept) + "\n")
    return path


@pytest.mark.parametrize("subject,accessions,expected", [
    ("", ["P_ACTIVE"], "P_ACTIVE"),                                         # default subject = analysis id
    ("Serine/threonine-protein kinase · P_ACTIVE", ["P_ACTIVE"], "P_ACTIVE"),  # browser-import style name
    ("P_APO", ["P_ACTIVE", "P_APO"], "P_APO"),                              # subject picks one of several
])
def test_actstate_structure_is_named_by_accession(tmp_path, subject, accessions, expected):
    table = write_table(tmp_path / "annotations.tsv", accessions)
    assert store_module._actstate_structure_accession(table, subject or "site-case") == expected


@pytest.mark.parametrize("accessions,message", [
    (["P_ACTIVE", "P_APO"], "several accessions"),
    ([], "no accessions"),
])
def test_actstate_structure_ambiguity_blocks(tmp_path, accessions, message):
    table = write_table(tmp_path / "annotations.tsv", accessions)
    with pytest.raises(AnalysisError, match=message):
        store_module._actstate_structure_accession(table, "site-case")


def test_actstate_accession_columns_match_actstate():
    from actstate.io import COLUMN_ALIASES
    assert store_module._ACTSTATE_ACCESSION_COLUMNS == COLUMN_ALIASES["accession"]


def test_actstate_unsafe_accession_is_refused(tmp_path):
    table = tmp_path / "annotations.tsv"
    table.write_text("Entry\tProtein names\n../evil\tx\n")
    with pytest.raises(AnalysisError, match="file name"):
        store_module._actstate_structure_accession(table, "site-case")


@pytest.mark.parametrize("subject", ["", "Serine/threonine-protein kinase · P_ACTIVE"])
def test_actstate_through_the_store_sees_the_supplied_structure(tmp_path, subject):
    """Run the functional-site case through the store with real ActState.

    StructQC and SiteContext are stubbed (their own suites cover them); only
    the hand-off to ActState is under test here.
    """
    from yauvi_platform.structural_workbench import template_artifact
    name, _, content = template_artifact("functional_site_annotations")
    site = tmp_path / name
    site.write_bytes(content if isinstance(content, bytes) else content.encode())
    table = write_table(tmp_path / "annotations.tsv", ["P_ACTIVE"])
    fasta = (ACT / "sequences.fasta").read_text().splitlines()
    start = fasta.index(">sp|P_ACTIVE|EXAMPLE")
    (tmp_path / "seq.fasta").write_text("\n".join(fasta[start:start + 2]) + "\n")
    store = StructuralAnalysisStore(tmp_path / "ws")
    store.create("site", analysis_type="functional_site_state", question="q", subject_id=subject)
    for role, path in [("structure", ACT / "structures/P_ACTIVE.pdb"), ("reference_fasta", tmp_path / "seq.fasta"),
                       ("site_annotations", site), ("uniprot_annotations", table)]:
        store.add_file("site", role=role, path=path)
    real_execute = store._execute

    def execute(command, **kwargs):
        return real_execute(command, **kwargs) if "actstate.cli" in command else 0

    def structqc(manifest, inputs, run_dir, **kwargs):
        path = run_dir / "structqc-stub.json"; path.write_text("{}"); return path, 0

    store._execute = execute
    store._run_structqc = structqc
    record = store.run("site")
    assert record["status"] == "completed", record
    run_dir = store.cases_root / "site/runs" / record["run_id"]
    result = json.loads((run_dir / "outputs/activity_state/ACTIVITY_STATE.json").read_text())
    (assessment,) = result["assessments"]
    geometry = next(s for s in assessment["signals"] if s["name"] == "geometry")
    assert geometry["state"] == "supported"
