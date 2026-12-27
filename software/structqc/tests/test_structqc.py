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


def _gapped(tmp_path, labels=True, missing=range(12, 25)):
    """A straight CA-N-C chain of MKTAYIAKQRGSGSLLDEWVNPQGSGSTTRHLIV with residues 12 to 24 missing. G is on both sides of the gap."""
    seq = 'MKTAYIAKQRGSGSLLDEWVNPQGSGSTTRHLIV'
    names = {'A': 'ALA', 'R': 'ARG', 'N': 'ASN', 'D': 'ASP', 'C': 'CYS', 'Q': 'GLN', 'E': 'GLU', 'G': 'GLY', 'H': 'HIS', 'I': 'ILE', 'L': 'LEU',
             'K': 'LYS', 'M': 'MET', 'F': 'PHE', 'P': 'PRO', 'S': 'SER', 'T': 'THR', 'W': 'TRP', 'Y': 'TYR', 'V': 'VAL'}
    rows, serial = [], 0
    for n, letter in enumerate(seq, 1):
        if n in missing:
            continue
        for atom, dx, element in (('N', 0.0, 'N'), ('CA', 1.2, 'C'), ('C', 2.4, 'C'), ('O', 2.4, 'O')):
            serial += 1
            x, y = n * 3.7 + dx, 1.2 if atom == 'O' else 0.0
            rows.append((serial, atom, names[letter], n, x, y, element))
    if not labels:
        path = tmp_path / 'gap.pdb'
        path.write_text(''.join(f'ATOM  {s:5d}  {a:<3s} {r} A{n:4d}    {x:8.3f}{y:8.3f}{0.0:8.3f}  1.00 10.00          {e:>2s}\n' for s, a, r, n, x, y, e in rows) + 'END\n')
        return path, seq
    path = tmp_path / 'gap.cif'
    path.write_text('data_gap\n_entry.id gap\nloop_\n_entity.id\n_entity.type\n1 polymer\nloop_\n_entity_poly_seq.entity_id\n_entity_poly_seq.num\n_entity_poly_seq.mon_id\n'
                    + ''.join(f'1 {n} {names[c]}\n' for n, c in enumerate(seq, 1))
                    + 'loop_\n' + ''.join(f'_atom_site.{c}\n' for c in ('group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id', 'label_entity_id',
                      'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num'))
                    + ''.join(f'ATOM {s} {e} {a} . {r} A 1 {n} ? {x:.3f} {y:.3f} 0.000 1.00 10.00 {n} A 1\n' for s, a, r, n, x, y, e in rows))
    return path, seq


def _true_places():
    return [n for n in range(1, 35) if not 12 <= n <= 24]


def test_a_residue_beside_a_gap_sits_where_the_file_says(tmp_path):
    path, seq = _gapped(tmp_path)
    found = analyze(path, reference_sequence=seq, chain='A')
    assert [r['sequence_index'] for r in found['residues']] == _true_places()
    assert found['completeness']['mapped_residues'] == 21 and 'undecided_residues' not in found['completeness']
    per = analyze(path, reference_sequence=seq, per_chain=True)
    assert [r['sequence_index'] for r in per['residues']] == _true_places()


def test_without_labels_bonded_residues_stay_together(tmp_path):
    path, seq = _gapped(tmp_path, labels=False)
    found = analyze(path, reference_sequence=seq, chain='A')
    assert [r['sequence_index'] for r in found['residues']] == _true_places()
    assert not any('sequence_index_alternatives' in r for r in found['residues'])


def test_a_place_that_cannot_be_decided_is_marked():
    from structqc.core import place_on_reference
    reference = 'MKTAYIAKQRDESTLLDESTWVNPQHLIVCC'
    observed = 'MKTAYIAKQR' + 'ST' + 'WVNPQHLIVCC'                       # ST stands at 13 and at 19
    joined = [True] * 9 + [False] + [True] + [False] + [True] * 10 + [False]
    places, _, open_ = place_on_reference(observed, reference, joined=joined)
    assert {places[10], *open_[10]} == {13, 19} and {places[11], *open_[11]} == {14, 20} and set(open_) == {10, 11}


def test_a_deletion_in_the_construct_marks_both_sides():
    from structqc.core import place_on_reference
    reference, polymer = 'MKTAYIAKQRGSLLDEWVNPGHHLIVCCMW', 'MKTAYIAKQRGHHLIVCCMW'
    places, _, open_ = place_on_reference(polymer, reference, labels=list(range(1, 21)), polymer=polymer)
    assert {places[10], *open_[10]} == {11, 21} and set(open_) == {10}


def test_labels_decide_although_a_letter_differs():
    from structqc.core import place_on_reference
    unit = 'GELPEKSKLQEIYQELTRLKAAV'
    polymer = unit * 2 + unit.replace('TRL', 'TEL')
    observed = unit.replace('TRL', 'TEL')                              # fits the third repeat best; the file says the first
    places, summary, _ = place_on_reference(observed, polymer, labels=list(range(1, 24)), polymer=polymer, joined=[True] * 22 + [False])
    assert [places[i] for i in range(23)] == list(range(1, 24)) and summary['identity_fraction'] == round(22 / 23, 6)
    nonsense, _, _ = place_on_reference('WVNPQHLIVC', 'MKTAYIAKQRWVNPQHLIVC', labels=list(range(1, 11)), polymer='MKTAYIAKQRWVNPQHLIVC', joined=[True] * 9 + [False])
    assert nonsense[0] == 11                                           # labels that contradict the letters are not used


def test_the_profile_places_the_first_residue_the_same_way(tmp_path):
    from structqc.profile import profile_structure
    import json
    path, seq = _gapped(tmp_path, missing=[1, *range(3, 9)])          # K2 alone, then Q9 onward; K8 is the tempting wrong place
    told = json.dumps(profile_structure(path, reference_sequence=seq, reference_id='x'))
    assert '"first_mapped_reference_position": 2' in told


def test_near_identical_repeats_are_not_settled_by_one_letter():
    from structqc.core import place_on_reference
    unit = 'GELPEKSKLQEIYQELTRLKAAV'
    reference = unit * 2 + unit.replace('TRL', 'TEL')
    observed = 'GELSEKSKLQEIYQELTELKAAV'                                # 22 of 23 letters in the third repeat, 21 in the others
    places, _, open_ = place_on_reference(observed, reference, joined=[True] * 22 + [False])
    assert {places[0], *open_[0]} == {1, 24, 47} and set(open_) == set(range(23))
    exact, _, none = place_on_reference(unit.replace('TRL', 'TEL'), reference, joined=[True] * 22 + [False])
    assert exact[0] == 47 and none == {}


def test_an_undecided_place_is_marked_in_the_result(tmp_path):
    path, seq = _gapped(tmp_path, labels=False, missing=[1, *range(3, 9)])  # K2 alone, then Q9 onward; K8 fits as well, and one cut-off letter may not belong at all
    found = analyze(path, reference_sequence=seq, chain='A')
    marked = {r['auth_seq_id']: {r['sequence_index'], *r['sequence_index_alternatives']} for r in found['residues'] if 'sequence_index_alternatives' in r}
    assert marked == {2: {2, 8, None}} and found['completeness']['undecided_residues'] == 1
    assert any('more than one place' in w for w in found['warnings'])
    per = analyze(path, reference_sequence=seq, per_chain=True)
    assert [r['auth_seq_id'] for r in per['residues'] if 'sequence_index_alternatives' in r] == [2]


# Short chains that fail when one safeguard is taken away. observed, reference, '-' = bonded to the next residue, true positions (0 = none)
_CROWDED = [
    ('GSHMWHTLGLFLDDRHVYINCNTVK', 'PNGYIRHAGVHWAWHTLGLFTRHVYINCNTVK', '---|------|-------------|', [0] * 4 + [*range(14, 21)] + [0] * 3 + [*range(22, 33)]),
    ('GSHMDVLSTHFGSRQMKMTAPWCWFWNYYGKN', 'DVTRSFCVCLMNDSTHFGSRQMKMTAPWCWFWNYYGKN', '-----||------------------------|', [0] * 4 + [1, 2, 10] + [*range(14, 39)]),
    ('FQMCDLYSLIYFDFRPIYPATTVANTF', 'FQMCDQYNWKPCLYSLIYFDIYPATTVANTF', '----|----------|----------|', [*range(1, 6)] + [*range(13, 21)] + [0] * 3 + [*range(21, 32)]),
    ('MNHHHHHIYESNIIKGQRYTKDVNVSNTQHTQDAVT', 'RGIFHYHHTAWMVEYESNIIKGQRYTKNVSNTQHTQDAVT', '-----|-|---------------------------|', [0] * 6 + [7, 8] + [*range(15, 28)] + [0] * 2 + [*range(28, 41)]),
]


def test_a_stretch_without_room_does_not_push_the_protein_away():
    from structqc.core import _sequence_map, place_on_reference
    for observed, reference, bonds, true in _CROWDED:
        places, _, open_ = place_on_reference(observed, reference, joined=[b == '-' for b in bonds])
        matched = lambda found: sum(reference[p - 1] == observed[i] for i, p in found.items())
        assert matched(places) >= matched(_sequence_map(observed, reference)[0])
        silent = [i for i, p in enumerate(true) if p and places.get(i) != p and p not in open_.get(i, [])]
        assert not silent, (observed, silent)


# --- residues the file itself calls added ---

_NATURAL = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALR'


def _told(notes, *parts):
    return {'notes': dict(notes), 'parts': [('UniProt P1', *parts)]}


def test_a_tag_named_by_the_file_gets_no_position():
    from structqc.core import place_on_reference, place_polymer
    polymer = 'GSSGSSG' + _NATURAL[20:80]                              # the tag letters also occur further on, by chance
    n = len(polymer); labels = list(range(1, n + 1)); told = _told({i: 'expression tag' for i in range(1, 8)}, 8, n)
    before, _, _ = place_on_reference(polymer, _NATURAL, labels=labels, polymer=polymer)
    assert any(i in before for i in range(7))                          # without the note, letters alone place part of it
    places, summary, open_ = place_on_reference(polymer, _NATURAL, labels=labels, polymer=polymer, told=told)
    assert places == {i + 7: i + 21 for i in range(60)} and open_ == {} and summary['left_out_residues'] == 7
    assert set(place_polymer(polymer, _NATURAL, told)[2].values()) == {'expression tag'}


def test_a_reference_that_contains_the_tag_keeps_it():
    from structqc.core import place_on_reference
    polymer = 'GSSGSSG' + _NATURAL[20:80]; n = len(polymer); labels = list(range(1, n + 1))
    told = _told({i: 'expression tag' for i in range(1, 8)}, 8, n)
    for reference, shift in ((polymer, 0), ('WWWWW' + polymer + 'WWWWW', 5)):
        places, summary, open_ = place_on_reference(polymer, reference, labels=labels, polymer=polymer, told=told)
        assert places == {i: i + 1 + shift for i in range(n)} and open_ == {} and 'left_out_residues' not in summary


def test_an_added_residue_with_the_right_letter_beside_the_protein_is_marked():
    from structqc.core import place_on_reference
    polymer = 'WW' + _NATURAL[19] + _NATURAL[20:80]; n = len(polymer); labels = list(range(1, n + 1))
    places, _, open_ = place_on_reference(polymer, _NATURAL, labels=labels, polymer=polymer, told=_told({1: 'linker', 2: 'linker', 3: 'linker'}, 4, n))
    assert places[2] == 20 and open_ == {2: [None]} and 0 not in places and 1 not in places


def test_a_fusion_partner_gets_no_position():
    from structqc.core import place_on_reference
    partner = 'KIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQV'; polymer = partner + _NATURAL[30:]; n = len(polymer); labels = list(range(1, n + 1))
    told = {'notes': {}, 'parts': [('UniProt P2', 1, len(partner)), ('UniProt P1', len(partner) + 1, n)]}
    places, summary, _ = place_on_reference(polymer, _NATURAL, labels=labels, polymer=polymer, told=told)
    assert places == {len(partner) + i: 31 + i for i in range(len(_NATURAL) - 30)} and summary['left_out_residues'] == len(partner)
    other, _, _ = place_on_reference(polymer, 'M' + partner + 'GG', labels=labels, polymer=polymer, told=told)   # the partner's own sequence
    assert other == {i: i + 2 for i in range(len(partner))}


def test_the_end_of_a_whole_sequence_carries_on_directly():
    from structqc.core import place_polymer
    reference = _NATURAL + 'WWWWWWWW' + _NATURAL[60:62]
    places, open_, _ = place_polymer(_NATURAL[:62], reference)
    assert places == {i: i + 1 for i in range(62)}
    assert all(None not in others for others in open_.values()) and set(open_) <= {60, 61}


def _with_notes(path, tag):
    path.write_text(path.read_text() + """#
loop_
_struct_ref.id
_struct_ref.db_name
_struct_ref.pdbx_db_accession
_struct_ref.entity_id
1 UNP P1 1
#
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
1 1 %d 999
#
loop_
_struct_ref_seq_dif.align_id
_struct_ref_seq_dif.seq_num
_struct_ref_seq_dif.details
%s
#
""" % (tag + 1, '\n'.join(f"1 {i} 'expression tag'" for i in range(1, tag + 1))))


def test_the_result_and_the_profile_read_the_notes_of_the_file(tmp_path):
    from structqc.profile import profile_structure
    import json
    path, seq = _gapped(tmp_path, missing=[]); _with_notes(path, 3)
    reference = 'WYWYW' + seq[3:]
    found = analyze(path, reference_sequence=reference, chain='A'); rows = found['residues'][:4]
    assert [r['sequence_index'] for r in rows] == [None, None, None, 6]
    assert [r.get('no_position_reason') for r in rows] == ['expression tag'] * 3 + [None]
    assert any('the file itself says' in w and 'expression tag (3)' in w for w in found['warnings'])
    assert 'no_position_reason' not in json.dumps(analyze(path, reference_sequence=seq, chain='A')['residues'])
    assert '"first_mapped_reference_position": 6' in json.dumps(profile_structure(path, reference_sequence=reference, reference_id='x'))


def test_the_notes_of_a_pdb_file_are_read_too():
    from structqc.core import _header_notes, _place
    head = ('DBREF  1ABC A    4    63  UNP    P1       XXX_HUMAN       21     80\n'
            + ''.join(f'SEQADV 1ABC {r} A {i:>4}  UNP  P1                  EXPRESSION TAG\n' for i, r in ((1, 'GLY'), (2, 'ALA'), (3, 'ALA'))))
    told = _header_notes(head)['A']
    assert told == {'notes': {(1, ''): 'expression tag', (2, ''): 'expression tag', (3, ''): 'expression tag'}, 'parts': [('UniProt P1', 4, 63)]}
    observed = 'GAA' + _NATURAL[20:80]
    places, _, _, why = _place(observed, _NATURAL, None, None, [True] * 62 + [False], told, [(i, '') for i in range(1, 64)])
    assert places == {i + 3: i + 21 for i in range(60)} and set(why) == {0, 1, 2}


def test_the_result_reads_the_notes_of_a_pdb_file(tmp_path):
    path, seq = _gapped(tmp_path, labels=False, missing=[])
    first = [r['auth_seq_id'] for r in analyze(path, chain='A')['residues']][:3]
    path.write_text(''.join(f'SEQADV 1ABC XXX A {n:>4}  UNP  P1                  EXPRESSION TAG\n' for n in first) + path.read_text())
    rows = analyze(path, reference_sequence='WYWYW' + seq[3:], chain='A')['residues'][:4]
    assert [(r['sequence_index'], r.get('no_position_reason')) for r in rows] == [(None, 'expression tag')] * 3 + [(6, None)]


def test_the_exact_construct_as_reference_leaves_no_doubt():
    from structqc.core import place_polymer
    polymer = 'S' + _NATURAL[20:80]; told = _told({1: 'expression tag'}, 2, 61)
    assert place_polymer(polymer, polymer, told) == ({i: i + 1 for i in range(61)}, {}, {})
    assert place_polymer(polymer, polymer + 'WWW', told)[1] == {0: [None]}        # a longer reference: the S may be chance


def test_residues_outside_every_linked_part_count_as_added():
    from structqc.core import place_polymer
    polymer = 'GSSGSSG' + _NATURAL[20:80]
    places, _, why = place_polymer(polymer, _NATURAL, _told({}, 8, 67))
    assert places == {i + 7: i + 21 for i in range(60)} and set(why.values()) == {'not linked to a sequence database'}


def test_a_letter_beside_the_protein_counts_only_when_bonded():
    from structqc.core import _place
    observed = 'S' + _NATURAL[20:80]; told = _told({1: 'expression tag'}, 2, 61); numbers = list(range(1, 62))
    for bonded, places in ((True, {0: 20}), (False, {})):
        found = _place(observed, _NATURAL, None, None, [bonded] + [True] * 59 + [False], told, numbers)
        assert {i: p for i, p in found[0].items() if i == 0} == places


def test_a_linker_does_not_pull_the_protein_out_of_place():
    from structqc.core import place_polymer
    polymer = 'EYHGLHDGADAQIVKYSYGGSGSGSKWTDSLHLFSMLNEIMKAMAIWYHNVEKDC'         # GSGSGS stands in place of the loop PTLFV
    reference = 'HFGDVCEYHGLHDGADAQIVKYSYGPTLFVKWTDSLHLFSMLNEIMKAMAIWYHNVEKDC'
    told = {'notes': {i: 'linker' for i in range(20, 26)}, 'parts': [('U', 1, 19), ('U', 26, 55)]}
    places, open_, why = place_polymer(polymer, reference, told)
    assert places == {**{i: i + 7 for i in range(19)}, **{i: i + 6 for i in range(25, 55)}} and open_ == {} and len(why) == 6


def test_an_added_residue_never_takes_a_place_the_protein_holds():
    from structqc.core import place_polymer
    polymer = _NATURAL[:30] + _NATURAL[30] + _NATURAL[30:60]                   # one extra residue, the same letter as the next
    places, _, why = place_polymer(polymer, _NATURAL, {'notes': {31: 'insertion'}, 'parts': [('U', 1, 30), ('U', 32, 61)]})
    assert places == {**{i: i + 1 for i in range(30)}, **{i: i for i in range(31, 61)}} and why == {30: 'insertion'}



def _link(first, last, name, long=False):
    if long:
        return f"DBREF1 1XYZ A {first:>4}  {last:>4}  UNP                  {name + '_XXXXX':<20}\nDBREF2 1XYZ A     {name:<22}     {1:>10}  {last - first + 1:>10}\n"
    return f"DBREF  1XYZ A {first:>4}  {last:>4}  UNP    {name:<8} ABCD_HUMAN   {1:>5}  {last - first + 1:>5}\n"


def test_links_with_a_long_accession_and_unreadable_ones_are_read_as_such():
    from structqc.core import _header_notes
    assert _header_notes(_link(1, 40, 'P01112') + _link(41, 168, 'A0A0K8P6T7', long=True)) == {
        'A': {'notes': {}, 'parts': [('UniProt P01112', 1, 40), ('UniProt A0A0K8P6T7', 41, 168)]}}
    assert _header_notes(_link(1, 40, 'P01112').replace('   1 ', '   ? ', 1))['A'] == {'notes': {}, 'parts': [], 'unread': True}


def test_a_link_list_with_a_part_missing_does_not_push_the_protein_out():
    from structqc.core import place_polymer
    partner = 'WYHWCWYHCWWHYCWHWYCHW' * 2; core = _NATURAL[20:80]
    for parts in ([('UniProt P2', 1, 42)], [('UniProt P2', 1, 42), ('UniProt P1', 43, 102)]):
        places, _, why = place_polymer(partner + core, _NATURAL, {'notes': {}, 'parts': parts})
        assert places == {42 + i: 21 + i for i in range(60)} and set(why) == set(range(42))


def test_a_partner_that_resembles_the_target_does_not_fill_a_gap_in_it():
    import random
    from structqc.core import place_polymer
    r = random.Random(5); letters = 'ACDEFGHIKLMNPQRSTVWY'
    for _ in range(10):
        target = ''.join(r.choice(letters) for _ in range(120)); alike = ''.join(x if r.random() < .6 else r.choice(letters) for x in target)
        core, true = target[:50] + target[62:], [*range(1, 51), *range(63, 121)]
        places, open_, _ = place_polymer(core + alike, target, {'notes': {}, 'parts': [('UniProt P1', 1, 108), ('UniProt P2', 109, 228)]})
        assert {i: p for i, p in places.items() if i not in open_} == {i: p for i, p in enumerate(true) if i not in open_}


def test_a_changed_residue_beside_the_tag_stays_beside_the_protein():
    from structqc.core import place_polymer
    core = _NATURAL[20:79] + ('W' if _NATURAL[79] != 'W' else 'Y'); reference = _NATURAL[:82]
    places, open_, _ = place_polymer(core + 'KKKK', reference, {'notes': {i: 'expression tag' for i in range(61, 65)}, 'parts': [('UniProt P1', 1, 60)]})
    assert {i: places.get(i) for i in range(60)} == {i: 21 + i for i in range(60)} and 59 in open_
