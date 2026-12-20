from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path

import pytest

from structqc.cli import main
from structqc.core import InputError, analyze, read_validation_report, write_outputs


PDB = """\
ATOM      1  N   ALA A   1      -1.200   0.000   0.000  1.00 91.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00 91.00           C
ATOM      3  C   ALA A   1       1.300   0.000   0.000  1.00 91.00           C
ATOM      4  O   ALA A   1       2.100   0.300   0.000  1.00 91.00           O
ATOM      5  N   GLY A   2       1.500   1.200   0.000  1.00 82.00           N
ATOM      6  CA  GLY A   2       2.700   1.500   0.000  1.00 82.00           C
ATOM      7  C   GLY A   2       3.600   0.400   0.000  1.00 82.00           C
ATOM      8  O   GLY A   2       4.800   0.600   0.000  1.00 82.00           O
TER
END
"""


def fixture(tmp_path: Path) -> Path:
    path = tmp_path / "model.pdb"
    path.write_text(PDB)
    return path


def test_unknown_provenance_stays_unknown(tmp_path):
    doc = analyze(fixture(tmp_path))
    assert doc["provenance"]["class"] == "unknown"
    assert doc["completeness"]["state"] == "unevaluated"


def test_predicted_confidence_is_declared(tmp_path):
    doc = analyze(fixture(tmp_path), provenance={"class": "predicted", "method": "AlphaFold"})
    assert [r["plddt"] for r in doc["residues"]] == [91.0, 82.0]


def test_outputs_are_deterministic_and_relative(tmp_path):
    source = fixture(tmp_path)
    doc = analyze(source, provenance={"class": "predicted", "method": "AlphaFold"})
    first, second = tmp_path / "a", tmp_path / "b"
    write_outputs(first, doc)
    write_outputs(second, doc)
    assert {p.name: p.read_bytes() for p in first.iterdir()} == {p.name: p.read_bytes() for p in second.iterdir()}
    assert str(tmp_path) not in (first / "STRUCTURE_EVIDENCE.json").read_text()


def test_cli_contract(tmp_path, capsys):
    assert main(["describe"]) == 0
    assert json.loads(capsys.readouterr().out)["module_id"] == "structure_quality"
    source = fixture(tmp_path)
    provenance = tmp_path / "provenance.json"
    provenance.write_text('{"class":"predicted","method":"AlphaFold"}')
    assert main(["run", "--structure", str(source), "--provenance", str(provenance), "--out", str(tmp_path / "out")]) == 0


def test_external_validation_is_checksum_bound_and_can_be_required(tmp_path):
    source = fixture(tmp_path)
    provenance = tmp_path / "provenance.json"
    provenance.write_text('{"class":"predicted","method":"AlphaFold"}')
    report = tmp_path / "validation.xml"
    report.write_text('<validation clashscore="2.5" rama_outlier_percent="0.2"/>')
    imported = read_validation_report(report)
    assert imported["metrics"]["clashscore"] == 2.5
    assert main(["run", "--structure", str(source), "--provenance", str(provenance),
                 "--validation-report", str(report), "--require-external-validation",
                 "--out", str(tmp_path / "validated")]) == 0
    assert main(["run", "--structure", str(source), "--provenance", str(provenance),
                 "--require-external-validation", "--out", str(tmp_path / "incomplete")]) == 1


def test_wwpdb_validation_attributes_do_not_confuse_percentiles_with_metrics(tmp_path):
    report = tmp_path / "wwpdb-validation.xml"
    report.write_text(
        '<wwPDB-validation-information><Entry PDB-resolution="1.50" clashscore="0.00" '
        'percent-rama-outliers="0.20" percent-rota-outliers="1.30" '
        'absolute-percentile-clashscore="100.0"/></wwPDB-validation-information>'
    )
    metrics = read_validation_report(report)["metrics"]
    assert metrics == {
        "clashscore": 0.0,
        "ramachandran_outliers_percent": 0.2,
        "resolution_angstrom": 1.5,
        "rotamer_outliers_percent": 1.3,
    }


def test_atom_order_does_not_change_residue_quality(tmp_path):
    original = fixture(tmp_path)
    lines = original.read_text().splitlines()
    reordered = tmp_path / "reordered.pdb"
    reordered.write_text("\n".join([*reversed(lines[:4]), *reversed(lines[4:8]), *lines[8:], ""]))
    provenance = {"class": "predicted", "method": "AlphaFold"}
    left = analyze(original, provenance=provenance)
    right = analyze(reordered, provenance=provenance)
    assert left["chain_summaries"] == right["chain_summaries"]
    assert left["residues"] == right["residues"]


# Multi-chain mapping, DNA/RNA residues and PAE size (2026-11-27), on synthetic
# structures built at run time.
import pytest  # noqa: E402
from structqc.core import InputError, protein_chain_ids  # noqa: E402

MC_SEQUENCE = "MKTAYI"
MC_THREE = {"M": "MET", "K": "LYS", "T": "THR", "A": "ALA", "Y": "TYR", "I": "ILE"}


def _mc_atom(serial, name, resname, chain, number, x, y, z, element, record="ATOM"):
    label = f" {name:<3s}" if len(name) < 4 else name
    return (f"{record:<6s}{serial:5d} {label:<4s} {resname:>3s} {chain}{number:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 50.00          {element:>2s}")


def _mc_peptide(chain, z, sequence=MC_SEQUENCE, first=1, serial=1):
    """A straight, unbroken backbone: each C sits 1.7 A from the next residue's N."""
    lines = []
    for i, letter in enumerate(sequence):
        x = 3.8 * i
        for name, dx, dy, element in (("N", 0.0, 0.0, "N"), ("CA", 1.46, 0.0, "C"),
                                      ("C", 2.4, 0.9, "C"), ("O", 2.4, 2.1, "O")):
            lines.append(_mc_atom(serial, name, MC_THREE[letter], chain, first + i, x + dx, dy, z, element))
            serial += 1
    return lines, serial


def _mc_nucleotides(chain, names, z, first=1, serial=1):
    lines = []
    for i, name in enumerate(names):
        for atom, dx, element in (("P", 0.0, "P"), ("C1'", 2.0, "C")):
            lines.append(_mc_atom(serial, atom, name, chain, first + i, 6.0 * i + dx, 5.0, z, element))
            serial += 1
    return lines, serial


def _mc_write(tmp_path, name, *blocks):
    text = []
    for block in blocks:
        text.extend(block)
        text.append("TER")
    path = tmp_path / name
    path.write_text("\n".join(text + ["END"]) + "\n", encoding="utf-8")
    return path


def _mc_dimer(tmp_path):
    a, serial = _mc_peptide("A", 0.0)
    b, _ = _mc_peptide("B", 20.0, serial=serial)
    return _mc_write(tmp_path, "dimer.pdb", a, b)


def _mc_fasta(tmp_path):
    path = tmp_path / "reference.fasta"
    path.write_text(">synthetic\n" + MC_SEQUENCE + "\n", encoding="utf-8")
    return path


def test_default_multichain_run_warns_and_keeps_its_old_numbers(tmp_path):
    document = analyze(_mc_dimer(tmp_path), reference_sequence=MC_SEQUENCE)
    warning = [w for w in document["warnings"] if "concatenated chains (A, B)" in w]
    assert len(warning) == 1 and "Re-run once per chain" in warning[0]
    # The engine default is unchanged on purpose (adopted records depend on it): one
    # reference laid across both chains still reads as complete coverage, while half of
    # the residues have no reference position.
    assert document["completeness"]["coverage_fraction"] == 1.0
    assert any(row["sequence_index"] is None for row in document["residues"])
    assert "chain_mode" not in document["coordinate"]
    assert all("completeness" not in row for row in document["chain_summaries"])


def test_per_chain_mode_gives_each_chain_its_own_map(tmp_path):
    document = analyze(_mc_dimer(tmp_path), reference_sequence=MC_SEQUENCE, per_chain=True)
    assert not any("concatenated" in w for w in document["warnings"])
    assert document["coordinate"]["chain_mode"] == "per_chain"
    assert document["completeness"]["state"] == "evaluated_per_chain"
    assert document["completeness"]["protein_chains"] == ["A", "B"]
    assert "coverage_fraction" not in document["completeness"]
    for summary in document["chain_summaries"]:
        assert summary["completeness"]["coverage_fraction"] == 1.0
        assert summary["completeness"]["identity_fraction"] == 1.0
        assert summary["completeness"]["mapped_residues"] == len(MC_SEQUENCE)
    for chain in "AB":
        positions = [row["sequence_index"] for row in document["residues"] if row["chain_id"] == chain]
        assert positions == list(range(1, len(MC_SEQUENCE) + 1))


def test_per_chain_without_reference_stays_unevaluated(tmp_path):
    document = analyze(_mc_dimer(tmp_path), per_chain=True)
    assert document["completeness"]["state"] == "unevaluated"
    assert {row["completeness"]["state"] for row in document["chain_summaries"]} == {"unevaluated"}


def test_cli_per_chain_records_the_mode_and_default_does_not(tmp_path):
    structure, fasta = _mc_dimer(tmp_path), _mc_fasta(tmp_path)
    common = ["run", "--structure", str(structure), "--reference-fasta", str(fasta)]
    assert main(common + ["--per-chain", "--out", str(tmp_path / "per")]) == 1  # unknown provenance
    assert main(common + ["--out", str(tmp_path / "default")]) == 1
    per = json.loads((tmp_path / "per" / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    default = json.loads((tmp_path / "default" / "RUN_MANIFEST.json").read_text(encoding="utf-8"))
    assert per["parameters"]["per_chain"] is True
    assert "per_chain" not in default["parameters"]


def test_one_chain_and_per_chain_together_are_refused(tmp_path, capsys):
    structure = _mc_dimer(tmp_path)
    with pytest.raises(InputError, match="not both"):
        analyze(structure, chain="A", per_chain=True)
    assert main(["validate", "--structure", str(structure), "--chain", "A", "--per-chain"]) == 2
    assert "not both" in capsys.readouterr().err


def test_protein_chain_ids_ignore_nucleic_acid_chains_and_read_suffixless_copies(tmp_path):
    protein, serial = _mc_peptide("A", 0.0)
    dna, _ = _mc_nucleotides("B", ["DA", "DT", "DG"], 15.0, serial=serial)
    structure = _mc_write(tmp_path, "complex.pdb", protein, dna)
    assert protein_chain_ids(structure) == ["A"]
    copy = tmp_path / "content-addressed-object"
    copy.write_bytes(_mc_dimer(tmp_path).read_bytes())
    assert protein_chain_ids(copy, file_name="dimer.pdb") == ["A", "B"]


def test_dna_and_rna_residues_stay_out_of_the_protein_sequence(tmp_path):
    protein, serial = _mc_peptide("A", 0.0)
    rna_in_chain, serial = _mc_nucleotides("A", ["A", "U"], 0.0, first=50, serial=serial)
    dna, _ = _mc_nucleotides("B", ["DA", "DT", "DG"], 15.0, serial=serial)
    structure = _mc_write(tmp_path, "complex.pdb", protein + rna_in_chain, dna)
    document = analyze(structure, reference_sequence=MC_SEQUENCE, chain="A")
    summary = document["chain_summaries"][0]
    assert summary["sequence"] == MC_SEQUENCE and summary["nonstandard_residues"] == 0
    assert summary["nucleic_acid_residues"] == 2
    assert document["completeness"]["coverage_fraction"] == 1.0
    assert any("chain A: 2 DNA/RNA residue(s)" in w for w in document["warnings"])
    with pytest.raises(InputError, match="no amino-acid residues"):
        analyze(structure, chain="B")


def test_protein_only_output_has_no_nucleic_acid_fields(tmp_path):
    document = analyze(_mc_dimer(tmp_path), chain="A")
    assert all("nucleic_acid_residues" not in row for row in document["chain_summaries"])
    assert not any("DNA/RNA" in w for w in document["warnings"])


def test_pae_must_match_the_selected_model_size(tmp_path):
    protein, _ = _mc_peptide("A", 0.0)
    structure = _mc_write(tmp_path, "model.pdb", protein)
    size = len(MC_SEQUENCE)
    good = analyze(structure, pae=[[1.0] * size for _ in range(size)])
    assert good["pae"]["state"] == "evaluated" and good["pae"]["size"] == size
    with pytest.raises(InputError, match=f"PAE is {size - 1} x {size - 1} but the selected model has {size}"):
        analyze(structure, pae=[[1.0] * (size - 1) for _ in range(size - 1)])


def _entry_file(tmp_path, entry="1GFL", revisions=((9, "2026-01-02"), (10, "2026-08-12")), comment=""):
    """The fixture as mmCIF, with an entry ID and a revision history."""
    from Bio.PDB import MMCIFIO, PDBParser
    writer, text = MMCIFIO(), io.StringIO()
    writer.set_structure(PDBParser(QUIET=True).get_structure("x", io.StringIO(PDB)))
    writer.save(text)
    body = text.getvalue().split("\n", 1)[1]
    rows = "".join(f"{number} {date}\n" for number, date in revisions)
    path = tmp_path / "entry.cif"
    path.write_text(f"{comment}data_{entry}\n_entry.id {entry}\n#\nloop_\n_pdbx_audit_revision_history.ordinal\n"
                    f"_pdbx_audit_revision_history.revision_date\n{rows}#\n{body}")
    return path


def _report(tmp_path, entry="1GFL", number="10", date="2026-08-12", extra=""):
    path = tmp_path / "report.xml"
    path.write_text(f'<wwPDB-validation-information><Entry pdbid="{entry}" PDB-revision-number="{number}" '
                    f'PDB-revision-date="{date}" clashscore="1"{extra}/></wwPDB-validation-information>')
    return path


def _external(structure, report):
    doc = analyze(structure, validation_report=read_validation_report(report))
    return doc["external_validation"], [w for w in doc["warnings"] if "validation report" in w]


def test_the_report_of_another_entry_is_refused_and_writes_nothing(tmp_path, capsys):
    source, report = _entry_file(tmp_path), _report(tmp_path, entry="2H5Q")
    out = tmp_path / "out"
    assert main(["run", "--structure", str(source), "--validation-report", str(report), "--out", str(out)]) == 2
    said = capsys.readouterr().err
    assert "1GFL" in said and "2H5Q" in said
    assert not out.exists() or not any(out.iterdir())


def test_the_report_of_another_entry_is_refused_for_a_pdb_file_too(tmp_path):
    source = fixture(tmp_path)
    source.write_text("HEADER    " + " " * 52 + "1GFL\n" + PDB)
    with pytest.raises(InputError, match="entry mismatch"):
        _external(source, _report(tmp_path, entry="2H5Q"))
    external, warned = _external(source, _report(tmp_path))
    assert external["identity"]["state"] == "entry_match_coordinates_unverified" and len(warned) == 1


def test_the_same_entry_and_revision_is_imported_without_a_warning(tmp_path):
    external, warned = _external(_entry_file(tmp_path), _report(tmp_path))
    assert external["state"] == "imported" and external["metrics"] == {"clashscore": 1.0}
    assert external["identity"]["state"] == "entry_and_revision_match" and not warned
    assert "declared_identity" not in external


@pytest.mark.parametrize("number,date", [("9", "2026-01-02"), ("10", "2026-01-02"), ("", "")])
def test_another_or_unstated_revision_is_imported_with_a_warning(tmp_path, number, date):
    external, warned = _external(_entry_file(tmp_path), _report(tmp_path, number=number, date=date))
    assert external["state"] == "imported"
    assert external["identity"]["state"] == "entry_match_coordinates_unverified" and len(warned) == 1


def test_a_declared_checksum_decides_even_when_entry_and_revision_match(tmp_path):
    source = _entry_file(tmp_path)
    with pytest.raises(InputError, match="checksum mismatch"):
        _external(source, _report(tmp_path, extra=f' structure_sha256="{"0" * 64}"'))
    right = hashlib.sha256(source.read_bytes()).hexdigest()
    external, warned = _external(source, _report(tmp_path, extra=f' structure_sha256="{right}"'))
    assert external["identity"]["state"] == "declared_coordinate_hash_match" and not warned


def test_the_short_and_long_form_of_a_pdb_id_are_one_entry(tmp_path):
    both = ' extended_pdbid="pdb_00001gfl"'
    assert _external(_entry_file(tmp_path), _report(tmp_path, extra=both))[0]["identity"]["state"] == "entry_and_revision_match"
    long_file = _entry_file(tmp_path, entry="pdb_00001gfl", comment="# a comment first\n")
    assert _external(long_file, _report(tmp_path))[0]["identity"]["state"] == "entry_and_revision_match"
    with pytest.raises(InputError, match="entry mismatch"):
        _external(long_file, _report(tmp_path, entry="2H5Q"))


def test_a_report_that_names_nothing_is_imported_as_before_and_labeled(tmp_path):
    report = tmp_path / "validation.json"
    report.write_text('{"source": "invented", "clashscore": 2.5}')
    external, warned = _external(fixture(tmp_path), report)
    assert external["state"] == "imported" and external["metrics"] == {"clashscore": 2.5}
    assert external["identity"]["state"] == "unverified" and not warned


def test_a_report_for_a_file_that_names_no_entry_is_imported_with_a_warning(tmp_path):
    external, warned = _external(fixture(tmp_path), _report(tmp_path))
    assert external["state"] == "imported" and external["identity"]["state"] == "unverified" and len(warned) == 1
