from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from assembly_context import core
from assembly_context.core import analyze, write_outputs


def transform(text: str) -> str:
    output = []
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            x, y, z = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            x, y, z = -y + 11.0, x - 7.0, z + 3.0
            line = line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
        output.append(line)
    return "\n".join(output) + "\n"


def reverse_chain_blocks(text: str) -> str:
    lines = text.splitlines()
    split = lines.index("TER")
    second_end = len(lines) - 2
    return "\n".join([*lines[split + 1:second_end + 1], *lines[:split + 1], "END", ""])


def pdb(chain_b_x=3.0):
    return f"""\
ATOM      1  N   ALA A   1      -1.200   0.000   0.000  1.00 20.00           N
ATOM      2  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C
ATOM      3  C   ALA A   1       1.300   0.000   0.000  1.00 20.00           C
ATOM      4  O   ALA A   1       2.100   0.300   0.000  1.00 20.00           O
TER
ATOM      5  N   GLY B   1       {chain_b_x:5.1f}   0.000   0.000  1.00 20.00           N
ATOM      6  CA  GLY B   1       {chain_b_x+1.2:5.1f}   0.000   0.000  1.00 20.00           C
ATOM      7  C   GLY B   1       {chain_b_x+2.5:5.1f}   0.000   0.000  1.00 20.00           C
ATOM      8  O   GLY B   1       {chain_b_x+3.3:5.1f}   0.300   0.000  1.00 20.00           O
TER
END
"""


def test_contacts_and_burial(tmp_path: Path):
    isolated = tmp_path / "isolated.pdb"; assembly = tmp_path / "assembly.pdb"
    isolated.write_text(pdb(30.0)); assembly.write_text(pdb(3.0))
    digest = hashlib.sha256(isolated.read_bytes()).hexdigest()
    manifest = {"subject": {"id": "Q"}, "coordinate": {"sha256": digest}}
    doc = analyze(manifest, isolated, assembly, subject_chain="A", relationship="exact_protein", expected_chains=["A", "B"])
    assert doc["interfaces"]
    assert doc["surface"]["buried_sasa_A2"] > 0
    assert doc["assembly"]["lower_bound"] is False


def test_partial_assembly_is_a_lower_bound(tmp_path: Path):
    isolated = tmp_path / "isolated.pdb"; assembly = tmp_path / "assembly.pdb"
    isolated.write_text(pdb(30.0)); assembly.write_text(pdb(3.0))
    digest = hashlib.sha256(isolated.read_bytes()).hexdigest()
    doc = analyze({"subject": {"id": "Q"}, "coordinate": {"sha256": digest}}, isolated, assembly,
                  subject_chain="A", relationship="homolog_assembly", expected_chains=["A", "B", "C"])
    assert doc["assembly"]["complete"] is False
    out = tmp_path / "out"; write_outputs(out, doc)
    assert (out / "ASSEMBLY_LAYER.json").is_file()


def test_rigid_transform_and_chain_order_do_not_change_interface_geometry(tmp_path):
    isolated = tmp_path / "isolated.pdb"; assembly = tmp_path / "assembly.pdb"
    isolated.write_text(pdb(30.0)); assembly.write_text(pdb(3.0))
    manifest = {"subject": {"id": "Q"}, "coordinate": {"sha256": hashlib.sha256(isolated.read_bytes()).hexdigest()}}
    original = analyze(manifest, isolated, assembly, subject_chain="A", relationship="exact_protein", expected_chains=["A", "B"])

    moved_isolated = tmp_path / "moved_isolated.pdb"; moved_assembly = tmp_path / "moved_assembly.pdb"
    moved_isolated.write_text(transform(isolated.read_text())); moved_assembly.write_text(transform(assembly.read_text()))
    moved_manifest = {"subject": {"id": "Q"}, "coordinate": {"sha256": hashlib.sha256(moved_isolated.read_bytes()).hexdigest()}}
    moved = analyze(moved_manifest, moved_isolated, moved_assembly, subject_chain="A", relationship="exact_protein", expected_chains=["A", "B"])

    reversed_assembly = tmp_path / "reversed_assembly.pdb"; reversed_assembly.write_text(reverse_chain_blocks(assembly.read_text()))
    reversed_doc = analyze(manifest, isolated, reversed_assembly, subject_chain="A", relationship="exact_protein", expected_chains=["A", "B"])
    assert original["interfaces"] == moved["interfaces"] == reversed_doc["interfaces"]
    assert original["surface"] == moved["surface"] == reversed_doc["surface"]


def _operator_mmcif(path: Path) -> None:
    gemmi = pytest.importorskip("gemmi")
    structure = gemmi.Structure()
    structure.name = "synthetic_operator_fixture"
    structure.cell = gemmi.UnitCell(100, 100, 100, 90, 90, 90)
    structure.spacegroup_hm = "P 1"
    try:
        model = gemmi.Model(1)
    except TypeError:  # Gemmi 0.6 accepts the deposited model name as text.
        model = gemmi.Model("1")
    chain = gemmi.Chain("A")
    residue = gemmi.Residue()
    residue.name = "ALA"
    residue.seqid = gemmi.SeqId(1, " ")
    for serial, (name, element, xyz) in enumerate((
        ("N", "N", (0.0, 0.0, 0.0)),
        ("CA", "C", (1.2, 0.0, 0.0)),
        ("C", "C", (2.4, 0.0, 0.0)),
        ("O", "O", (3.1, 0.4, 0.0)),
    ), 1):
        atom = gemmi.Atom()
        atom.name = name
        atom.element = gemmi.Element(element)
        atom.pos = gemmi.Position(*xyz)
        atom.serial = serial
        residue.add_atom(atom)
    chain.add_residue(residue)
    model.add_chain(chain)
    structure.add_model(model)
    structure.setup_entities()
    structure.assign_subchains()
    structure.assign_label_seq_id()
    subchain = structure[0][0][0].subchain
    assembly = gemmi.Assembly("1")
    generator = gemmi.Assembly.Gen()
    generator.subchains = [subchain]
    for name, offset in (("1", 0.0), ("2", 4.0)):
        operator = gemmi.Assembly.Operator()
        operator.name = name
        transform_value = gemmi.Transform()
        transform_value.vec.x = offset
        operator.transform = transform_value
        generator.operators.append(operator)
    assembly.generators.append(generator)
    structure.assemblies.append(assembly)
    structure.make_mmcif_document().write_file(str(path))


def test_gemmi_applies_declared_mmcif_assembly_operators(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(core.shutil, "which", lambda _name: None)
    isolated = tmp_path / "isolated.pdb"
    isolated.write_text(pdb(30.0))
    assembly = tmp_path / "assembly.cif"
    _operator_mmcif(assembly)
    manifest = {
        "subject": {"id": "Q"},
        "coordinate": {"sha256": hashlib.sha256(isolated.read_bytes()).hexdigest()},
    }
    document = analyze(
        manifest, isolated, assembly, subject_chain="A", relationship="exact_protein",
        assembly_id="1", expected_chains=["A"],
    )
    application = document["assembly"]["metadata"]["operator_application"]
    assert application["operator_backend"] == "gemmi"
    assert application["operator_state"] == "applied"
    assert document["config"]["resolved_subject_chain"] == "A1"
    assert document["assembly"]["chains_observed"] == ["A1", "A2"]
    assert document["interfaces"]


def test_available_freesasa_runtime_is_invoked_and_named(tmp_path: Path, monkeypatch):
    executable = tmp_path / "freesasa"
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import json, pathlib, sys\n"
        "assert '--depth=chain' in sys.argv\n"
        "assert '--output-depth=chain' not in sys.argv\n"
        "isolated = pathlib.Path(sys.argv[-1]).name == 'isolated.pdb'\n"
        "total = 100.0 if isolated else 150.0\n"
        "chains = [{'label':'A','area':{'total':100.0 if isolated else 60.0}}]\n"
        "if not isolated: chains.append({'label':'B','area':{'total':90.0}})\n"
        "print(json.dumps({'results':[{'structure':[{'area':{'total':total},'chains':chains}]}]}))\n"
    )
    executable.chmod(0o755)
    monkeypatch.setattr(core.shutil, "which", lambda name: str(executable) if name == "freesasa" else None)
    isolated = tmp_path / "isolated.pdb"
    assembly = tmp_path / "assembly.pdb"
    isolated.write_text(pdb(30.0))
    assembly.write_text(pdb(3.0))
    manifest = {
        "subject": {"id": "Q"},
        "coordinate": {"sha256": hashlib.sha256(isolated.read_bytes()).hexdigest()},
    }
    document = analyze(
        manifest, isolated, assembly, subject_chain="A", relationship="exact_protein",
        expected_chains=["A", "B"],
    )
    assert document["methods"]["sasa"] == "freesasa_lee_richards_default_single_thread"
    assert document["surface"] == {
        "subject_isolated_sasa_A2": 100.0,
        "subject_assembly_sasa_A2": 60.0,
        "buried_sasa_A2": 40.0,
    }


def test_explicit_biopython_backend_does_not_launch_freesasa(monkeypatch):
    from Bio.PDB import PDBParser
    from io import StringIO
    from assembly_context.core import _sasa, InputError
    model=PDBParser(QUIET=True).get_structure('synthetic',StringIO(
        'ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\nEND\n'))[0]
    def forbidden(*args,**kwargs):
        raise AssertionError('Explicit Biopython selection invoked FreeSASA')
    monkeypatch.setattr('assembly_context.core._freesasa_document',forbidden)
    monkeypatch.setattr('assembly_context.core.shutil.which',lambda name:'/unavailable/freesasa')
    isolated,assembled,method=_sasa(model['A'],model,'biopython')
    assert isolated==assembled and isolated>0 and method=='biopython_shrake_rupley_240_canonical_frame'
    with pytest.raises(InputError,match='Unknown SASA'):_sasa(model['A'],model,'unrecognized')


# --- 06c: model choice, atom scope and unresolved residues (synthetic, built here) ---

def _atom_line(serial, name, resname, chain, seq, xyz, element, record="ATOM"):
    field = f" {name:<3}" if len(name) < 4 and len(element) == 1 else f"{name:<4}"
    x, y, z = xyz
    return (f"{record:<6}{serial:>5} {field} {resname:>3} {chain}{seq:>4}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {element:>2}")


def _residue(chain, seq, slot, resname="ALA", dy=0.0, record="ATOM"):
    """Backbone atoms on the x axis: consecutive slots are peptide-linked (C-N 1.3 A)."""
    x = 3.8 * slot
    atoms = [("N", (x - 1.2, dy, 0.0), "N"), ("CA", (x, dy, 0.0), "C"),
             ("C", (x + 1.3, dy, 0.0), "C"), ("O", (x + 1.3, dy + 1.2, 0.0), "O")]
    if resname == "MSE":
        atoms.append(("SE", (x, dy - 1.9, 0.0), "SE"))
    return [(name, resname, chain, seq, xyz, element, record) for name, xyz, element in atoms]


def _pdb_text(rows, header=""):
    lines = [header] if header else []
    lines += [_atom_line(i, *row[:6], record=row[6]) for i, row in enumerate(rows, 1)]
    return "\n".join(lines + ["END", ""])


def _run(tmp_path, assembly_text, name="assembly.pdb", **options):
    isolated = tmp_path / "isolated.pdb"
    isolated.write_text(pdb(30.0))
    assembly = tmp_path / name
    assembly.write_text(assembly_text)
    manifest = {"subject": {"id": "Q"}, "coordinate": {"sha256": hashlib.sha256(isolated.read_bytes()).hexdigest()}}
    options.setdefault("expected_chains", ["A", "B"])
    return analyze(manifest, isolated, assembly, subject_chain="A", relationship="exact_protein", **options)


OLD_TOP_LEVEL_KEYS = {"schema_version", "module_id", "subject", "coordinate_sha256", "assembly_sha256",
                      "input_sha256", "reference", "assembly", "methods", "config", "surface",
                      "interfaces", "residue_contacts", "limitations"}


def test_single_model_default_run_adds_nothing(tmp_path):
    doc = _run(tmp_path, pdb(3.0))
    assert set(doc) == OLD_TOP_LEVEL_KEYS
    assert set(doc["assembly"]["metadata"]) == {"format", "assembly_id", "operator_expressions", "asym_ids",
                                                "operator_application"}
    assert set(doc["methods"]) == {"contact_geometry", "contact_cutoff_A", "sasa"}
    assert set(doc["config"]) == {"subject_chain", "resolved_subject_chain", "relationship", "assembly_id",
                                  "chains_expected", "contact_cutoff_A"}
    assert "_model_selection" not in doc["assembly"]["metadata"]["operator_application"]


def _two_models():
    near = _pdb_text(_residue("A", 1, 0) + _residue("B", 1, 0, "GLY", dy=4.0)).replace("END\n", "")
    far = _pdb_text(_residue("A", 1, 0) + _residue("B", 1, 0, "GLY", dy=40.0)).replace("END\n", "")
    return f"MODEL        1\n{near}ENDMDL\nMODEL        2\n{far}ENDMDL\nEND\n"


def test_multi_model_file_records_the_model_read_and_warns(tmp_path):
    doc = _run(tmp_path, _two_models())
    assert doc["assembly"]["metadata"]["model_selection"] == {
        "model_count": 2, "selected_model": 1, "selection": "first_model_by_default"}
    assert doc["interfaces"]  # model 1 is read, as before
    assert len(doc["warnings"]) == 1 and "holds 2 models; only model 1 was read" in doc["warnings"][0]


def test_declared_model_is_read_and_named(tmp_path):
    doc = _run(tmp_path, _two_models(), model=2)
    assert doc["assembly"]["metadata"]["model_selection"] == {
        "model_count": 2, "selected_model": 2, "selection": "declared"}
    assert doc["config"]["model"] == 2
    assert doc["interfaces"] == [] and "warnings" not in doc
    with pytest.raises(core.InputError, match="model 5 is not in assembly.pdb; models present: 1, 2"):
        _run(tmp_path, _two_models(), model=5)


def test_declared_model_on_a_single_model_file_is_named_and_numbers_do_not_move(tmp_path):
    plain = _run(tmp_path, pdb(3.0))
    declared = _run(tmp_path, pdb(3.0), model=1)
    assert declared["assembly"]["metadata"]["model_selection"] == {
        "model_count": 1, "selected_model": 1, "selection": "declared"}
    assert declared["interfaces"] == plain["interfaces"] and declared["surface"] == plain["surface"]


def test_cli_prints_the_multi_model_warning_and_keeps_the_exit_code(tmp_path, capsys):
    from assembly_context.cli import main
    isolated = tmp_path / "isolated.pdb"; isolated.write_text(pdb(30.0))
    assembly = tmp_path / "assembly.pdb"; assembly.write_text(_two_models())
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"subject": {"id": "Q"},
                                    "coordinate": {"sha256": hashlib.sha256(isolated.read_bytes()).hexdigest()}}))
    base = ["--manifest", str(manifest), "--isolated", str(isolated), "--assembly", str(assembly),
            "--subject-chain", "A", "--relationship", "exact_protein", "--expected-chains", "A,B"]
    assert main(["validate", *base]) == 0
    assert "warning: assembly.pdb holds 2 models" in capsys.readouterr().err
    assert main(["validate", *base, "--model", "2"]) == 0
    assert capsys.readouterr().err == ""


def _water_ligand_assembly(water_xyz=(3.8, 5.5, 0.0)):
    # Chains A and B are 9 A apart: no protein-protein contact. A water of chain A and
    # a zinc of chain A each sit within 5 A of chain B.
    rows = _residue("A", 1, 0) + _residue("B", 1, 0, "GLY", dy=9.0)
    rows.append(("O", "HOH", "A", 201, water_xyz, "O", "HETATM"))
    rows.append(("ZN", "ZN", "A", 301, (0.0, 5.0, 0.0), "ZN", "HETATM"))
    return _pdb_text(rows)


def test_waters_and_metals_count_as_contacts_unless_a_scope_is_named(tmp_path):
    default = _run(tmp_path, _water_ligand_assembly())
    contacting = {row["subject_resname"] for row in default["interfaces"]}
    assert contacting == {"HOH", "ZN"}  # today's behaviour, unchanged
    no_waters = _run(tmp_path, _water_ligand_assembly(), atom_scope="no_waters")
    assert {row["subject_resname"] for row in no_waters["interfaces"]} == {"ZN"}
    polymer = _run(tmp_path, _water_ligand_assembly(), atom_scope="polymer_only")
    assert polymer["interfaces"] == [] and polymer["residue_contacts"] == []
    for doc, scope in ((no_waters, "no_waters"), (polymer, "polymer_only")):
        assert doc["config"]["atom_scope"] == doc["methods"]["atom_scope"] == scope
        assert doc["atom_selection"]["scope"] == scope
        assert doc["atom_selection"]["rule"] == core.ATOM_SCOPES[scope]
    assert polymer["atom_selection"]["assembly_atoms_left_out_of_contacts"] == {
        "hydrogen": 0, "water": 1, "ligand_or_ion": 1}


def test_named_as_read_scope_keeps_every_number_and_says_so(tmp_path):
    default = _run(tmp_path, _water_ligand_assembly())
    named = _run(tmp_path, _water_ligand_assembly(), atom_scope="as_read")
    for key in ("interfaces", "residue_contacts", "surface", "assembly"):
        assert named[key] == default[key]
    assert named["config"]["atom_scope"] == "as_read"
    assert named["atom_selection"]["assembly_atoms_left_out_of_contacts"]["water"] == 0


def test_polymer_scope_surface_equals_the_same_file_without_waters_and_ligands(tmp_path):
    with_hetero = _run(tmp_path, _water_ligand_assembly(), sasa_backend="biopython", atom_scope="polymer_only")
    bare = _run(tmp_path, _pdb_text(_residue("A", 1, 0) + _residue("B", 1, 0, "GLY", dy=9.0)),
                sasa_backend="biopython")
    assert with_hetero["surface"] == bare["surface"]
    as_read = _run(tmp_path, _water_ligand_assembly(), sasa_backend="biopython")
    assert as_read["surface"] != bare["surface"]  # the water and zinc enter today's Biopython surface


def test_polymer_scope_keeps_a_modified_residue(tmp_path):
    rows = _residue("A", 1, 0, "MSE", record="HETATM") + _residue("B", 1, 0, "GLY", dy=4.0)
    doc = _run(tmp_path, _pdb_text(rows), atom_scope="polymer_only")
    assert {row["subject_resname"] for row in doc["interfaces"]} == {"MSE"}


def test_scope_that_empties_the_subject_is_refused(tmp_path):
    rows = [("ZN", "ZN", "A", 1, (0.0, 0.0, 0.0), "ZN", "HETATM")] + _residue("B", 1, 0, "GLY", dy=4.0)
    with pytest.raises(core.InputError, match="leaves no atoms in subject chain 'A'"):
        _run(tmp_path, _pdb_text(rows), atom_scope="polymer_only")
    with pytest.raises(core.InputError, match="atom_scope must be one of"):
        _run(tmp_path, pdb(3.0), atom_scope="protein")


def test_freesasa_reads_hetatm_records_only_when_a_named_scope_keeps_them(tmp_path, monkeypatch):
    log = tmp_path / "freesasa.log"
    executable = tmp_path / "freesasa"
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import json, pathlib, sys\n"
        f"log = pathlib.Path({str(log)!r})\n"
        "text = pathlib.Path(sys.argv[-1]).read_text()\n"
        "with log.open('a') as handle:\n"
        "    handle.write(json.dumps({'argv': sys.argv[1:-1], 'hoh': 'HOH' in text, 'zn': ' ZN ' in text}) + '\\n')\n"
        "print(json.dumps({'results':[{'structure':[{'area':{'total':10.0},"
        "'chains':[{'label':'A','area':{'total':8.0}}]}]}]}))\n")
    executable.chmod(0o755)
    monkeypatch.setattr(core.shutil, "which", lambda name: str(executable) if name == "freesasa" else None)
    calls = []
    for scope in (None, "no_waters", "polymer_only"):
        log.write_text("")
        _run(tmp_path, _water_ligand_assembly(), atom_scope=scope)
        calls.append([json.loads(line) for line in log.read_text().splitlines()])
    assert all("--hetatm" not in c["argv"] and c["hoh"] and c["zn"] for c in calls[0])  # as before
    assert all("--hetatm" in c["argv"] and not c["hoh"] and c["zn"] for c in calls[1])
    assert all("--hetatm" not in c["argv"] and not c["hoh"] and not c["zn"] for c in calls[2])


def _gapped_chain():
    # Chain A: 1-2 linked, 3-5 missing, 6-7 linked, 8-10 missing, 11. Chain B touches A2 only.
    rows = []
    for seq, slot in ((1, 0), (2, 1), (6, 5), (7, 6), (11, 10)):
        rows += _residue("A", seq, slot)
    return rows + _residue("B", 1, 1, "GLY", dy=4.0)


REMARK_465 = "\n".join([
    "REMARK 465 MISSING RESIDUES",
    "REMARK 465   M RES C SSSEQI",
    *(f"REMARK 465     GLY A {seq:>5}" for seq in (3, 4, 5, 8, 9, 10)),
])


def test_unresolved_residues_next_to_the_interface_are_reported_and_complete_is_unchanged(tmp_path):
    plain = _run(tmp_path, _pdb_text(_gapped_chain(), header=REMARK_465))
    assert "unresolved_residues" not in plain and "warnings" not in plain
    doc = _run(tmp_path, _pdb_text(_gapped_chain(), header=REMARK_465), report_unresolved=True)
    assert doc["assembly"]["complete"] is True and doc["assembly"]["lower_bound"] is False
    assert doc["config"]["report_unresolved"] is True
    report = doc["unresolved_residues"]
    breaks = [(b["after"][0], b["before"][0], b["numbering_gap"], b["at_interface"]) for b in report["chain_breaks"]]
    assert breaks == [(2, 6, 3, True), (7, 11, 3, False)]
    assert report["declared_unobserved"]["source"] == "pdb_remark_465"
    stretches = [(s["first"][0], s["last"][0], s["residue_count"], s["at_interface"])
                 for s in report["declared_unobserved"]["stretches"]]
    assert stretches == [(3, 5, 3, True), (8, 10, 3, False)]
    assert report["at_interface"] == {"chain_breaks": 1, "declared_stretches": 1}
    assert "'complete' does not count them" in doc["warnings"][0]
    for key in ("interfaces", "residue_contacts", "surface", "assembly"):
        assert doc[key] == plain[key]


def test_unresolved_report_reads_declared_residues_from_mmcif(tmp_path):
    gemmi = pytest.importorskip("gemmi")
    structure = gemmi.read_pdb_string(_pdb_text(_gapped_chain()))
    structure.setup_entities()
    text = structure.make_mmcif_document().as_string()
    text += "\n".join([
        "loop_", "_pdbx_unobs_or_zero_occ_residues.id", "_pdbx_unobs_or_zero_occ_residues.PDB_model_num",
        "_pdbx_unobs_or_zero_occ_residues.polymer_flag", "_pdbx_unobs_or_zero_occ_residues.occupancy_flag",
        "_pdbx_unobs_or_zero_occ_residues.auth_asym_id", "_pdbx_unobs_or_zero_occ_residues.auth_comp_id",
        "_pdbx_unobs_or_zero_occ_residues.auth_seq_id", "_pdbx_unobs_or_zero_occ_residues.PDB_ins_code",
        "1 1 Y 1 A GLY 3 ?", "2 1 Y 1 A GLY 4 ?", "3 1 Y 1 A GLY 5 ?", "4 1 Y 0 A GLY 9 ?", ""])
    doc = _run(tmp_path, text, name="assembly.cif", report_unresolved=True)
    declared = doc["unresolved_residues"]["declared_unobserved"]
    assert declared["source"] == "mmcif_pdbx_unobs_or_zero_occ_residues"
    # occupancy_flag 0 (zero occupancy, coordinates present) is not an unobserved residue
    assert [(s["first"][0], s["last"][0], s["at_interface"]) for s in declared["stretches"]] == [(3, 5, True)]


def test_new_options_parse_but_stay_out_of_help(capsys):
    from assembly_context.cli import main
    for command in ("run", "validate"):
        with pytest.raises(SystemExit):
            main([command, "--help"])
        text = capsys.readouterr().out
        assert "--model" not in text and "--atom-scope" not in text and "--report-unresolved" not in text
    with pytest.raises(SystemExit) as refused:
        main(["validate", "--manifest", "m", "--isolated", "i", "--assembly", "a", "--subject-chain", "A",
              "--relationship", "exact_protein", "--atom-scope", "protein"])
    assert refused.value.code == 2


# --- Multi-letter chain names (A-2, A-3 ...) must reach FreeSASA as one-letter PDB names.

def _renamed_mmcif(text: str, path: Path, names: dict[str, str]) -> None:
    # The same coordinates as ``text``, written as mmCIF with chains renamed (e.g. B -> A-2),
    # the way RCSB names symmetry copies in an expanded biological assembly.
    gemmi = pytest.importorskip("gemmi")
    structure = gemmi.read_pdb_string(text)
    for chain in structure[0]:
        chain.name = names.get(chain.name, chain.name)
    structure.setup_entities()
    structure.make_mmcif_document().write_file(str(path))


def _multi_letter_case(tmp_path: Path):
    # Chain order B, A-2 on purpose: the temporary one-letter names (A, B) collide with a real one.
    isolated = tmp_path / "isolated.cif"; assembly = tmp_path / "assembly.cif"
    _renamed_mmcif(pdb(30.0), isolated, {"A": "B", "B": "A-2"})
    _renamed_mmcif(pdb(3.0), assembly, {"A": "B", "B": "A-2"})
    manifest = {"subject": {"id": "Q"}, "coordinate": {"sha256": hashlib.sha256(isolated.read_bytes()).hexdigest()}}
    return manifest, isolated, assembly


def test_multi_letter_chain_names_are_sent_to_freesasa_as_one_letter_pdb(tmp_path: Path, monkeypatch):
    log = tmp_path / "freesasa.log"
    executable = tmp_path / "freesasa"
    executable.write_text(
        "#!/usr/bin/env python3\n"
        "import json, pathlib, sys\n"
        f"log = pathlib.Path({str(log)!r})\n"
        "path = pathlib.Path(sys.argv[-1])\n"
        "rows = [l for l in path.read_text().splitlines() if l.startswith(('ATOM', 'HETATM'))]\n"
        "with log.open('a') as handle: handle.write(json.dumps([path.suffix, '--cif' in sys.argv, sorted({r[20:22] for r in rows})]) + '\\n')\n"
        "area = {'ALA': 60.0, 'GLY': 90.0}\n"
        "chains = {}\n"
        "for r in rows: chains[r[21]] = area[r[17:20]]\n"
        "print(json.dumps({'results':[{'structure':[{'area':{'total':sum(chains.values())},\n"
        "  'chains':[{'label':k,'area':{'total':v}} for k, v in chains.items()]}]}]}))\n"
    )
    executable.chmod(0o755)
    monkeypatch.setattr(core.shutil, "which", lambda name: str(executable) if name == "freesasa" else None)
    manifest, isolated, assembly = _multi_letter_case(tmp_path)
    document = analyze(manifest, isolated, assembly, subject_chain="A-2", relationship="exact_protein",
                       expected_chains=["B", "A-2"])
    calls = [json.loads(line) for line in log.read_text().splitlines()]
    # Every FreeSASA call got a PDB file, no --cif, and one-letter chain names (column 21 blank).
    assert calls and all(suffix == ".pdb" and not cif for suffix, cif, _ in calls)
    assert all(name[0] == " " and name[1] != " " for _, _, names in calls for name in names)
    # The subject A-2 is the GLY chain: 90 in the assembly, whatever temporary letter it was given.
    assert document["methods"]["sasa"] == "freesasa_lee_richards_default_single_thread"
    assert document["surface"]["subject_assembly_sasa_A2"] == 90.0


@pytest.mark.skipif(core.shutil.which("freesasa") is None, reason="needs the real FreeSASA command line")
def test_real_freesasa_gives_the_same_surface_for_multi_letter_chain_names(tmp_path: Path):
    isolated = tmp_path / "isolated.pdb"; assembly = tmp_path / "assembly.pdb"
    isolated.write_text(pdb(30.0)); assembly.write_text(pdb(3.0))
    manifest = {"subject": {"id": "Q"}, "coordinate": {"sha256": hashlib.sha256(isolated.read_bytes()).hexdigest()}}
    one_letter = analyze(manifest, isolated, assembly, subject_chain="B", relationship="exact_protein",
                         expected_chains=["A", "B"])
    multi_dir = tmp_path / "multi"; multi_dir.mkdir()
    manifest2, isolated2, assembly2 = _multi_letter_case(multi_dir)
    multi = analyze(manifest2, isolated2, assembly2, subject_chain="A-2", relationship="exact_protein",
                    expected_chains=["B", "A-2"])
    assert multi["methods"]["sasa"] == one_letter["methods"]["sasa"] == "freesasa_lee_richards_default_single_thread"
    assert multi["surface"] == one_letter["surface"]


def _cif_text(rows, labels=True):
    """A small mmCIF. Each row: record, atom, residue, chain, number, sequence label ('.' = not in the polymer), xyz, element."""
    keys = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id", "label_asym_id",
            "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy",
            "B_iso_or_equiv", "auth_seq_id", "auth_asym_id", "pdbx_PDB_model_num"]
    lines = ["data_synthetic", "loop_", *("_atom_site." + key for key in keys)]
    for serial, (record, atom, name, chain, number, label, xyz, element) in enumerate(rows, 1):
        lines.append(" ".join(map(str, [record, serial, element, atom, ".", name, chain, 1, label if labels else ".", "?",
                                         *xyz, "1.00", "20.00", number, chain, 1])))
    return "\n".join(lines) + "\n#\n"


def _cif_residue(chain, number, label, name="ALA", y=0.0, record="ATOM"):
    return [(record, atom, name, chain, number, label, (x, y, 0.0), element)
            for atom, x, element in (("N", 0.0, "N"), ("CA", 1.45, "C"), ("C", 2.5, "C"), ("O", 3.1, "O"))]


def _classes(tmp_path, text):
    path = tmp_path / "entry.cif"
    path.write_text(text)
    _structure, model = core._load(path)
    return {(r.get_parent().id, r.id[1]): core._residue_class(r) for r in model.get_residues()}


def test_mmcif_polymer_labels_decide_what_belongs_to_a_chain(tmp_path):
    rows = (_cif_residue("A", 1, 1) + _cif_residue("A", 2, 2, "ZZZ", 4.0, "HETATM")
            + _cif_residue("A", 201, ".", "GLY", 12.0) + _cif_residue("A", 202, ".", "MSE", 20.0, "HETATM")
            + [("HETATM", "O", "HOH", "A", 301, ".", (0.0, 30.0, 0.0), "O")])
    assert _classes(tmp_path, _cif_text(rows)) == {
        ("A", 1): "polymer", ("A", 2): "polymer",              # an unlisted modified residue inside the chain
        ("A", 201): "ligand_or_ion", ("A", 202): "ligand_or_ion",  # free amino acids with ordinary names
        ("A", 301): "water"}


def test_a_free_amino_acid_is_left_out_of_polymer_only(tmp_path):
    rows = _cif_residue("A", 1, 1) + _cif_residue("B", 1, 1, "GLY", 9.0) + _cif_residue("A", 201, ".", "GLY", 5.0)
    default = _run(tmp_path, _cif_text(rows), name="assembly.cif")
    assert {row["subject_resname"] for row in default["interfaces"]} == {"GLY"}  # the default selection is unchanged
    polymer = _run(tmp_path, _cif_text(rows), name="assembly.cif", atom_scope="polymer_only")
    assert polymer["interfaces"] == []
    assert polymer["atom_selection"]["assembly_atoms_left_out_of_contacts"] == {
        "hydrogen": 0, "water": 0, "ligand_or_ion": 4}


def test_mmcif_without_any_polymer_label_falls_back_to_names(tmp_path):
    # Some writers leave every label_seq_id blank. Blank everywhere says nothing about membership.
    rows = _cif_residue("A", 1, 1) + _cif_residue("B", 1, 1, "GLY", 9.0)
    assert set(_classes(tmp_path, _cif_text(rows, labels=False)).values()) == {"polymer"}
