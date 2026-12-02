"""mmCIF support tests.

These are deliberately self-contained. The PDB tests in `test_structprep.py` skip
unless STRUCTPREP_TEST_STRUCTURES points at unshipped RCSB coordinates, so they do
not run in a clean checkout; the fixtures here are synthetic and always run.

One test encodes a mistake made while adding this support: `label_asym_id` was
rewritten along with `auth_asym_id`, which silently reassigned an entity label on
every ligand whose two identifiers differ. It changed 52 atom records in a real
cryo-EM entry while the run record claimed only a chain relabel.
"""
import json
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "src"))
from structprep.cli import main
from structprep.core import (InputError, default_policy, prepare, validate_policy,
                             write_outputs)

TAGS = """loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
"""

# The ZN sits 0.5 A from CA, so it is "contacting" and must be refused, not removed.
# Its label_asym_id is G while its auth_asym_id is A — the case that caused the bug.
ROWS_ONE_MODEL = """ATOM   1 N  N   . ALA A 1 1 ? 0.000 0.000 0.000 1.00 10.00 1   ALA A N  1
ATOM   2 C  CA  . ALA A 1 1 ? 1.500 0.000 0.000 1.00 10.00 1   ALA A CA 1
HETATM 3 O  O   . HOH B 2 . ? 50.000 50.000 50.000 1.00 20.00 101 HOH A O  1
HETATM 4 ZN ZN  . ZN  G 3 . ? 2.000 0.000 0.000 1.00 15.00 201 ZN  A ZN 1
HETATM 5 C  C1  . GOL C 4 . ? 1.600 1.000 0.000 1.00 25.00 301 GOL A C1 1
"""

ROWS_TWO_MODELS = ROWS_ONE_MODEL + """ATOM   6 N  N   . ALA A 1 1 ? 9.000 0.000 0.000 1.00 10.00 1   ALA A N  2
ATOM   7 C  CA  . ALA A 1 1 ? 10.500 0.000 0.000 1.00 10.00 1  ALA A CA 2
HETATM 8 ZN ZN  . ZN  G 3 . ? 11.000 0.000 0.000 1.00 15.00 201 ZN A ZN 2
"""


def _cif(rows: str) -> str:
    return ("data_TEST\n#\n_entry.id TEST\n#\n" + TAGS + rows
            + "#\n_struct.title 'content after the loop'\n#\n")


def write(tmp_path, text, name="case.cif"):
    path = tmp_path / name
    path.write_text(text)
    return path


# --- the contract the PDB path gives, on mmCIF ---------------------------------

def test_kept_atom_rows_are_reemitted_byte_for_byte(tmp_path):
    src = _cif(ROWS_ONE_MODEL)
    result = prepare(write(tmp_path, src))
    write_outputs(result, tmp_path / "out")
    prepared = (tmp_path / "out" / "PREPARED.cif").read_text()

    source_rows = {l for l in src.splitlines() if l.startswith(("ATOM", "HETATM"))}
    kept_rows = [l for l in prepared.splitlines() if l.startswith(("ATOM", "HETATM"))]
    assert kept_rows, "no atom rows survived"
    assert all(row in source_rows for row in kept_rows)


def test_everything_outside_the_loop_survives(tmp_path):
    src = _cif(ROWS_ONE_MODEL)
    result = prepare(write(tmp_path, src))
    write_outputs(result, tmp_path / "out")
    prepared = (tmp_path / "out" / "PREPARED.cif").read_text()

    assert "_entry.id TEST" in prepared                      # before the loop
    assert "_struct.title 'content after the loop'" in prepared   # after it
    before = [l for l in src.splitlines() if not l.startswith(("ATOM", "HETATM"))]
    after = [l for l in prepared.splitlines() if not l.startswith(("ATOM", "HETATM"))]
    assert before == after


def test_output_is_named_and_recorded_as_mmcif(tmp_path):
    result = prepare(write(tmp_path, _cif(ROWS_ONE_MODEL)))
    write_outputs(result, tmp_path / "out")
    assert (tmp_path / "out" / "PREPARED.cif").is_file()
    assert not (tmp_path / "out" / "PREPARED.pdb").exists()
    record = json.loads((tmp_path / "out" / "PREPARATION.json").read_text())
    assert record["coordinate_format"] == "mmcif"
    manifest = json.loads((tmp_path / "out" / "RUN_MANIFEST.json").read_text())
    assert "PREPARED.cif" in manifest["outputs"]


def test_solvent_goes_contacting_additive_is_refused_ion_is_kept(tmp_path):
    """The same decisions the PDB path makes, reached from mmCIF columns.

    HOH is solvent and far from the polymer, so it goes. GOL is a cryoprotectant —
    in DEFAULT_DROP — but sits 1.2 A from CA, so it is refused rather than removed.
    ZN is an ion, which is not dropped by default, so it is simply kept.
    """
    result = prepare(write(tmp_path, _cif(ROWS_ONE_MODEL)))
    removed = {a["resname"] for a in result["removed"]}
    kept = {a["resname"] for a in result["kept"]}
    assert "HOH" in removed
    assert {"ZN", "GOL"} <= kept
    assert [r["component"] for r in result["refusals"]] == ["GOL"]


def test_chain_selection_reads_auth_asym_id(tmp_path):
    result = prepare(write(tmp_path, _cif(ROWS_ONE_MODEL)), {"chains": ["A"]})
    assert result["counts"]["atoms_kept"] == 4      # ZN and GOL are auth chain A
    result_b = prepare(write(tmp_path, _cif(ROWS_ONE_MODEL)), {"chains": ["G"]})
    assert result_b["counts"]["atoms_kept"] == 0


# --- the regression -------------------------------------------------------------

def test_flatten_relabels_auth_asym_id_and_leaves_label_asym_id_alone(tmp_path):
    """label_asym_id is an entity label, not a chain name, and the two differ.

    Rewriting both made the ZN of auth chain A claim entity A as well, changing the
    deposited entity assignment under a record that said only chains were relabelled.
    """
    result = prepare(write(tmp_path, _cif(ROWS_TWO_MODELS)))
    write_outputs(result, tmp_path / "out")
    prepared = (tmp_path / "out" / "PREPARED.cif").read_text()
    zinc = [l.split() for l in prepared.splitlines() if " ZN " in f" {l} "]
    assert len(zinc) == 2, "both models' zinc atoms should survive"

    label_ids = {row[6] for row in zinc}
    auth_ids = {row[17] for row in zinc}
    assert label_ids == {"G"}, f"label_asym_id was rewritten: {label_ids}"
    assert len(auth_ids) == 2, f"auth_asym_id was not flattened to unique ids: {auth_ids}"
    assert result["counts"]["models_in"] == 2


def test_untouched_rows_are_not_rewritten_when_nothing_is_flattened(tmp_path):
    """A single-model file needs no relabelling, so every row is the source row."""
    src = _cif(ROWS_ONE_MODEL)
    result = prepare(write(tmp_path, src))
    write_outputs(result, tmp_path / "out")
    prepared = (tmp_path / "out" / "PREPARED.cif").read_text()
    for row in src.splitlines():
        if row.startswith("ATOM") or (row.startswith("HETATM") and " ZN " in f" {row} "):
            assert row in prepared


# --- refusals rather than guesses -----------------------------------------------

def test_multiline_value_in_the_loop_is_refused(tmp_path):
    rows = ROWS_ONE_MODEL + ";a multi-line value\n;\n"
    with pytest.raises(InputError, match="multi-line"):
        prepare(write(tmp_path, _cif(rows)))


def test_two_atom_site_loops_are_refused(tmp_path):
    text = _cif(ROWS_ONE_MODEL) + TAGS + ROWS_ONE_MODEL + "#\n"
    with pytest.raises(InputError, match="more than one"):
        prepare(write(tmp_path, text))


def test_missing_atom_site_loop_is_refused(tmp_path):
    with pytest.raises(InputError, match="no _atom_site loop"):
        prepare(write(tmp_path, "data_TEST\n#\n_entry.id TEST\n#\n"))


def test_ragged_row_count_is_refused(tmp_path):
    rows = ROWS_ONE_MODEL + "ATOM 5 N N . ALA A 1 1 ? 0.0 0.0\n"
    with pytest.raises(InputError, match="not whole"):
        prepare(write(tmp_path, _cif(rows)))


def test_missing_coordinate_column_is_refused(tmp_path):
    tags = TAGS.replace("_atom_site.Cartn_z\n", "")
    rows = "\n".join(" ".join(l.split()[:12] + l.split()[13:])
                     for l in ROWS_ONE_MODEL.strip().splitlines()) + "\n"
    with pytest.raises(InputError, match="Cartn_z"):
        prepare(write(tmp_path, "data_T\n#\n" + tags + rows + "#\n"))


def test_quoted_value_is_parsed_and_reemitted(tmp_path):
    """A quoted token holds a space, so the row's column count only survives if the
    tokeniser respects the quotes. auth_atom_id is read before label_atom_id."""
    rows = ROWS_ONE_MODEL.replace("201 ZN  A ZN 1", "201 ZN  A 'ZN A' 1")
    path = write(tmp_path, _cif(rows))
    result = prepare(path)
    names = {a["name"] for a in result["kept"] + result["removed"]}
    assert "ZN A" in names
    write_outputs(result, tmp_path / "out")
    assert "'ZN A'" in (tmp_path / "out" / "PREPARED.cif").read_text()


# --- more than one model: ensemble or biological assembly -----------------------
#
# Flattening turns each model into an extra chain. That is right for a biological
# assembly and wrong for an NMR ensemble. The PDB cases are here rather than in
# test_structprep.py because that file skips without unshipped coordinates.

PEPTIDE = [("N", 1, 0.0, 0.0, 0.0), ("CA", 1, 1.46, 0.0, 0.0), ("C", 1, 2.0, 1.42, 0.0),
           ("N", 2, 3.3, 1.55, 0.0), ("CA", 2, 3.97, 2.85, 0.0), ("C", 2, 5.47, 2.70, 0.4)]


def _conformer(shift: float) -> list[tuple]:
    """The same peptide in another shape: residue 2 swings by `shift` angstroms."""
    return [(n, r, x, y, z + (shift * (i - 2) if r == 2 else 0.0))
            for i, (n, r, x, y, z) in enumerate(PEPTIDE)]


def _symmetry_copy(atoms: list[tuple]) -> list[tuple]:
    """A twofold rotation and a translation: every internal distance is kept."""
    return [(n, r, 30.0 - x, -y, z) for n, r, x, y, z in atoms]


def _pdb_line(record, serial, name, resname, chain, resseq, x, y, z) -> str:
    return (f"{record:<6}{serial:>5} {name:<4} {resname:>3} {chain}{resseq:>4}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 10.00")


def _pdb_models(models: list[list[tuple]], *, method="SOLUTION NMR", extra=None) -> str:
    out = [f"EXPDTA    {method}"] if method else []
    for number, atoms in enumerate(models, start=1):
        out.append(f"MODEL     {number:>4}")
        for i, (name, resseq, x, y, z) in enumerate(atoms, start=1):
            out.append(_pdb_line("ATOM", i, name, "ALA", "A", resseq, x, y, z))
        out.extend((extra or {}).get(number, []))
        out.append("ENDMDL")
    return "\n".join(out) + "\nEND\n"


def _cif_models(models: list[list[tuple]]) -> str:
    rows, serial = [], 0
    for number, atoms in enumerate(models, start=1):
        for name, resseq, x, y, z in atoms:
            serial += 1
            rows.append(f"ATOM {serial} C {name} . ALA A 1 {resseq} ? {x:.3f} {y:.3f} "
                        f"{z:.3f} 1.00 10.00 {resseq} ALA A {name} {number}")
    return ("data_NMR\n#\n_exptl.method 'SOLUTION NMR'\n#\n" + TAGS
            + "\n".join(rows) + "\n#\n")


ENSEMBLE = [PEPTIDE, _conformer(0.4), _conformer(0.9)]
ASSEMBLY_COPIES = [PEPTIDE, _symmetry_copy(PEPTIDE)]


def _chains(path) -> list[str]:
    return [l[21] for l in path.read_text().splitlines() if l.startswith("ATOM")]


@pytest.mark.parametrize("name,text", [("nmr.pdb", _pdb_models(ENSEMBLE)),
                                       ("nmr.cif", _cif_models(ENSEMBLE)),
                                       ("undeclared.pdb", _pdb_models(ENSEMBLE, method=None))])
def test_an_ensemble_is_refused_instead_of_becoming_extra_chains(tmp_path, name, text):
    with pytest.raises(InputError, match="different shapes of the same molecule") as error:
        prepare(write(tmp_path, text, name))
    assert '{"model": 1}' in str(error.value) and '{"model": "all"}' in str(error.value)


def test_asking_for_flattening_by_the_old_default_key_is_not_enough(tmp_path):
    """default_policy() already says flatten_models, so it cannot count as asking."""
    with pytest.raises(InputError, match="different shapes"):
        prepare(write(tmp_path, _pdb_models(ENSEMBLE), "nmr.pdb"), default_policy())


@pytest.mark.parametrize("command", ["validate", "run"])
def test_the_command_exits_2_and_writes_nothing_for_an_ensemble(tmp_path, capsys, command):
    path = write(tmp_path, _pdb_models(ENSEMBLE), "nmr.pdb")
    extra = ["--out", str(tmp_path / "out")] if command == "run" else []
    assert main([command, "--structure", str(path), *extra]) == 2
    assert "different shapes" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_a_chosen_model_is_the_only_one_kept(tmp_path):
    path = write(tmp_path, _pdb_models(ENSEMBLE), "nmr.pdb")
    result = prepare(path, {"model": 2})
    write_outputs(result, tmp_path / "out")
    atoms = [l for l in (tmp_path / "out" / "PREPARED.pdb").read_text().splitlines()
             if l.startswith("ATOM")]
    second = _pdb_models(ENSEMBLE).split("ENDMDL")[1]
    assert len(atoms) == len(PEPTIDE) and all(line in second for line in atoms)
    assert _chains(tmp_path / "out" / "PREPARED.pdb") == ["A"] * len(PEPTIDE)
    record = json.loads((tmp_path / "out" / "PREPARATION.json").read_text())
    assert record["chain_remap"] == {} and record["policy"]["model"] == 2
    assert record["counts"]["models_in"] == 3
    assert any("model 2 of 3 was kept" in w for w in record["warnings"])
    removed = (tmp_path / "out" / "REMOVED.tsv").read_text()
    assert "model 1 not selected (kept model 2)" in removed
    assert "model 3 not selected (kept model 2)" in removed


def test_contact_protection_looks_only_at_the_chosen_model(tmp_path):
    """The glycerol of model 2 is far from model 2 and near model 1's coordinates."""
    far = [(n, r, x + 40.0, y, z) for n, r, x, y, z in _conformer(0.4)]
    gol = _pdb_line("HETATM", 90, "C1", "GOL", "A", 301, 1.46, 1.0, 0.0)
    path = write(tmp_path, _pdb_models([PEPTIDE, far], extra={2: [gol]}), "two.pdb")
    result = prepare(path, {"model": 2})
    assert result["refusals"] == []
    assert any(a["resname"] == "GOL" for a in result["removed"])


def test_all_models_can_still_be_asked_for_as_separate_chains(tmp_path):
    result = prepare(write(tmp_path, _pdb_models(ENSEMBLE), "nmr.pdb"), {"model": "all"})
    write_outputs(result, tmp_path / "out")
    assert sorted(set(_chains(tmp_path / "out" / "PREPARED.pdb"))) == ["A", "B", "C"]
    assert any("not extra copies" in w for w in result["warnings"])


def test_unflattened_mmcif_keeps_the_ensemble(tmp_path):
    source = _cif_models(ENSEMBLE)
    result = prepare(write(tmp_path, source, "nmr.cif"), {"flatten_models": False})
    write_outputs(result, tmp_path / "out")
    assert (tmp_path / "out" / "PREPARED.cif").read_text() == source


@pytest.mark.parametrize("choice", [{}, {"model": "all"}])
def test_unflattened_pdb_ensemble_is_refused_because_models_would_merge(tmp_path, choice):
    path = write(tmp_path, _pdb_models(ENSEMBLE), "nmr.pdb")
    with pytest.raises(InputError, match="merge into one model"):
        prepare(path, {"flatten_models": False, **choice})


def test_a_model_that_is_not_in_the_file_is_refused(tmp_path):
    path = write(tmp_path, _pdb_models(ENSEMBLE), "nmr.pdb")
    with pytest.raises(InputError, match="model 9 is not in the file; models present: 1, 2, 3"):
        prepare(path, {"model": 9})


@pytest.mark.parametrize("value", ["1", True, 1.5, "first"])
def test_a_model_value_that_is_not_a_number_or_all_is_refused(value):
    with pytest.raises(InputError, match="model number"):
        validate_policy({"model": value})


@pytest.mark.parametrize("method", ["X-RAY DIFFRACTION", "SOLUTION NMR", None])
def test_assembly_copies_are_flattened_as_before(tmp_path, method):
    """Rigid copies are an assembly whatever the method line says."""
    text = _pdb_models(ASSEMBLY_COPIES, method=method)
    result = prepare(write(tmp_path, text, "assembly.pdb"))
    write_outputs(result, tmp_path / "out")
    assert sorted(set(_chains(tmp_path / "out" / "PREPARED.pdb"))) == ["A", "B"]
    record = json.loads((tmp_path / "out" / "PREPARATION.json").read_text())
    assert record["warnings"] == [] and "model" not in record["policy"]


def test_models_holding_different_molecules_are_left_as_before(tmp_path):
    ligand_peptide = [(n, r + 100, x, y, z) for n, r, x, y, z in _conformer(0.9)]
    path = write(tmp_path, _pdb_models([PEPTIDE, ligand_peptide], method=None), "two.pdb")
    assert prepare(path)["counts"]["atoms_kept"] == 2 * len(PEPTIDE)


def test_the_default_policy_records_no_model_key():
    assert "model" not in default_policy()
    assert "model" not in validate_policy({})
    assert "model" not in validate_policy({"model": None})
