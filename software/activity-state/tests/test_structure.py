"""The structure reader."""
from __future__ import annotations

import pytest

from actstate.structure import StructureError, read_structure


def test_reads_residues_and_prefers_cb(write_pdb, clustered_triad):
    structure = read_structure(write_pdb("x.pdb", clustered_triad))
    assert len(structure.residues) == 3
    assert {r.atom_used for r in structure.residues} == {"CB"}
    assert structure.by_seq_id()[5].name == "HIS"


def test_glycine_falls_back_to_ca(write_pdb):
    structure = read_structure(write_pdb("g.pdb", [(1, "GLY", (0.0, 0.0, 0.0))]))
    assert structure.residues[0].atom_used == "CA"


def test_distance_between_residues(write_pdb, clustered_triad):
    residues = read_structure(write_pdb("x.pdb", clustered_triad)).by_seq_id()
    assert residues[5].distance_to(residues[9]) == pytest.approx(4.0, abs=0.01)


def test_one_letter_translation(write_pdb):
    structure = read_structure(write_pdb("x.pdb", [(1, "HIS", (0.0, 0.0, 0.0))]))
    assert structure.residues[0].one_letter == "H"


def test_water_and_buffer_are_not_candidate_cofactors(write_pdb, clustered_triad):
    structure = read_structure(
        write_pdb(
            "x.pdb",
            clustered_triad,
            heteroatoms=[("HOH", (9.0, 9.0, 9.0), "O"), ("GOL", (8.0, 8.0, 8.0), "C")],
        )
    )
    assert len(structure.heteroatoms) == 2
    # Counting a cryoprotectant as occupancy is how an apo structure gets
    # miscalled holo.
    assert structure.candidate_cofactors() == []


def test_a_real_ligand_is_a_candidate_cofactor(write_pdb, clustered_triad):
    structure = read_structure(
        write_pdb("x.pdb", clustered_triad, heteroatoms=[("ZN", (2.0, 1.5, 1.0), "ZN")])
    )
    assert [h.name for h in structure.candidate_cofactors()] == ["ZN"]


def test_alphafold_header_marks_a_prediction(write_pdb, clustered_triad):
    structure = read_structure(
        write_pdb(
            "m.pdb",
            clustered_triad,
            header="HEADER    PREDICTED MODEL\nREMARK   1 ALPHAFOLD DB PREDICTION\n",
        )
    )
    assert structure.is_predicted
    assert "AlphaFold" in structure.source_note


def test_alphafold_filename_marks_a_prediction(write_pdb, clustered_triad):
    structure = read_structure(write_pdb("AF-P12345-F1.pdb", clustered_triad))
    assert structure.is_predicted


def test_an_experimental_header_is_not_a_prediction(write_pdb, clustered_triad):
    structure = read_structure(
        write_pdb("e.pdb", clustered_triad, header="HEADER    HYDROLASE    01-JAN-26   0AAA\n")
    )
    assert not structure.is_predicted


def test_only_the_first_model_is_read(tmp_path):
    path = tmp_path / "nmr.pdb"
    path.write_text(
        "MODEL        1\n"
        "ATOM      1  CA  HIS A   5       0.000   0.000   0.000  1.00 50.00           C\n"
        "ENDMDL\n"
        "MODEL        2\n"
        "ATOM      2  CA  HIS A   5      99.000  99.000  99.000  1.00 50.00           C\n"
        "ENDMDL\n",
        encoding="utf-8",
    )
    structure = read_structure(path)
    assert structure.by_seq_id()[5].x == pytest.approx(0.0)


def test_missing_file_is_an_error(tmp_path):
    with pytest.raises(StructureError, match="not found"):
        read_structure(tmp_path / "absent.pdb")


def test_a_file_with_no_residues_is_an_error(tmp_path):
    path = tmp_path / "empty.pdb"
    path.write_text("HEADER    NOTHING\nEND\n", encoding="utf-8")
    with pytest.raises(StructureError, match="no amino-acid residues"):
        read_structure(path)


def test_malformed_coordinate_lines_are_skipped(tmp_path):
    path = tmp_path / "mixed.pdb"
    path.write_text(
        "ATOM      1  CA  HIS A   5     BAD_X   0.000   0.000  1.00 50.00           C\n"
        "ATOM      2  CA  ASP A   9       4.000   0.000   0.000  1.00 50.00           C\n",
        encoding="utf-8",
    )
    structure = read_structure(path)
    assert list(structure.by_seq_id()) == [9]


# --- mmCIF ---------------------------------------------------------------

MMCIF = """data_TEST
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.auth_asym_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.B_iso_or_equiv
ATOM 1 CB HIS A 5 0.000 0.000 0.000 50.00
ATOM 2 CB ASP A 9 4.000 0.000 0.000 50.00
ATOM 3 CB SER A 14 2.000 3.500 0.000 50.00
HETATM 4 ZN ZN A 901 2.000 1.500 1.000 30.00
#
"""


def test_mmcif_is_read_by_column_name(tmp_path):
    path = tmp_path / "x.cif"
    path.write_text(MMCIF, encoding="utf-8")
    structure = read_structure(path)
    assert sorted(structure.by_seq_id()) == [5, 9, 14]
    assert [h.name for h in structure.candidate_cofactors()] == ["ZN"]


def test_mmcif_without_atom_site_is_an_error(tmp_path):
    path = tmp_path / "bad.cif"
    path.write_text("data_TEST\n#\n_entry.id TEST\n", encoding="utf-8")
    with pytest.raises(StructureError, match="no atom_site"):
        read_structure(path)


# --- phosphorylated residues are polymer, not ligands ----------------------

PHOSPHO = [("SEP", "S"), ("TPO", "T"), ("PTR", "Y")]


@pytest.mark.parametrize(("name", "letter"), PHOSPHO)
@pytest.mark.parametrize("record", ["HETATM", "ATOM"])
def test_a_phospho_residue_is_read_as_a_polymer_residue(
    write_atoms, triad_entries, name, letter, record
):
    entries = triad_entries[:2] + [
        {"res": name, "seq": 14, "xyz": (2.0, 3.5, 0.0), "record": record}
    ]
    structure = read_structure(write_atoms("p.pdb", entries))
    assert structure.by_seq_id()[14].name == name
    assert structure.by_seq_id()[14].one_letter == letter
    assert structure.heteroatoms == ()


@pytest.mark.parametrize(("name", "letter"), PHOSPHO)
def test_a_phospho_residue_is_read_from_mmcif(tmp_path, name, letter):
    path = tmp_path / "p.cif"
    path.write_text(
        MMCIF.replace("ATOM 3 CB SER A 14", f"HETATM 3 CB {name} A 14"), encoding="utf-8"
    )
    structure = read_structure(path)
    assert structure.by_seq_id()[14].one_letter == letter
    assert [h.name for h in structure.heteroatoms] == ["ZN"]


# --- insertion codes -------------------------------------------------------


def test_insertion_codes_keep_residues_apart(write_atoms):
    # 52 is a glycine (CA only). Keyed on number alone, the CB of 52A replaced it.
    path = write_atoms("ab.pdb", [
        {"res": "GLY", "seq": 52, "xyz": (0.0, 0.0, 0.0)},
        {"res": "SER", "seq": 52, "ins": "A", "xyz": (9.0, 0.0, 0.0)},
        {"res": "TYR", "seq": 52, "ins": "B", "xyz": (18.0, 0.0, 0.0)},
    ])
    structure = read_structure(path)
    assert [(r.seq_id, r.ins_code, r.name) for r in structure.residues] == [
        (52, "", "GLY"), (52, "A", "SER"), (52, "B", "TYR")
    ]
    assert structure.by_seq_id()[52].name == "GLY"


def test_an_insertion_coded_residue_does_not_stand_in_for_the_plain_number(write_atoms):
    path = write_atoms("ab.pdb", [{"res": "SER", "seq": 52, "ins": "A", "xyz": (0.0, 0.0, 0.0)}])
    assert 52 not in read_structure(path).by_seq_id()


def test_mmcif_insertion_codes_keep_residues_apart(tmp_path):
    columns = ("group_PDB", "id", "label_atom_id", "label_comp_id", "auth_asym_id",
               "auth_seq_id", "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z")
    path = tmp_path / "ab.cif"
    path.write_text(
        "data_AB\n#\nloop_\n"
        + "".join(f"_atom_site.{c}\n" for c in columns)
        + "ATOM 1 CA GLY A 52 ? 0.000 0.000 0.000\n"
        + "ATOM 2 CB SER A 52 A 9.000 0.000 0.000\n#\n",
        encoding="utf-8",
    )
    structure = read_structure(path)
    assert [(r.seq_id, r.ins_code) for r in structure.residues] == [(52, ""), (52, "A")]
    assert structure.by_seq_id()[52].name == "GLY"
