from __future__ import annotations

import hashlib
from pathlib import Path

from site_context.core import analyze, write_outputs


PDB = """\
ATOM      1  N   SER A   1      -1.200   0.000   0.000  1.00 20.00           N
ATOM      2  CA  SER A   1       0.000   0.000   0.000  1.00 20.00           C
ATOM      3  C   SER A   1       1.300   0.000   0.000  1.00 20.00           C
ATOM      4  O   SER A   1       2.100   0.300   0.000  1.00 20.00           O
ATOM      5  OG  SER A   1       0.000   1.400   0.000  1.00 20.00           O
ATOM      6  N   HIS A   2       1.500   1.200   0.000  1.00 20.00           N
ATOM      7  CA  HIS A   2       2.700   1.500   0.000  1.00 20.00           C
ATOM      8  C   HIS A   2       3.600   0.400   0.000  1.00 20.00           C
ATOM      9  O   HIS A   2       4.800   0.600   0.000  1.00 20.00           O
HETATM   10 ZN    ZN A 101       0.500   2.000   0.000  1.00 20.00          ZN
TER
END
"""


def inputs(tmp_path: Path):
    path = tmp_path / "site.pdb"; path.write_text(PDB)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    manifest = {"subject": {"id": "ENZ"}, "coordinate": {"sha256": digest}, "residues": [
        {"chain_id": "A", "auth_seq_id": 1, "insertion_code": "", "one_letter": "S", "sequence_index": 1},
        {"chain_id": "A", "auth_seq_id": 2, "insertion_code": "", "one_letter": "H", "sequence_index": 2},
    ]}
    annotations = {"sites": [
        {"position": 1, "type": "active_site", "role": "nucleophile", "expected_residues": ["S", "C"]},
        {"position": 2, "type": "metal_ligand", "role": "metal_ligand", "expected_residues": ["H", "C", "D", "E"]},
    ], "declared_cofactors": [{"name": "zinc", "component_id": "ZN"}]}
    return path, manifest, annotations


def test_roles_cofactor_and_pockets_remain_separate(tmp_path):
    path, manifest, annotations = inputs(tmp_path)
    pocket = {"method": "fpocket", "pockets": [{"pocket_id": "P1", "score": 0.7,
              "residues": [{"chain_id": "A", "auth_seq_id": 1}]}]}
    doc = analyze(manifest, path, annotations, pocket_results=[pocket])
    assert {s["state"] for s in doc["sites"]} == {"role_compatible"}
    assert doc["cofactors"][0]["state"] == "observed_match"
    assert doc["pockets"][0]["method"] == "fpocket"
    out = tmp_path / "out"; write_outputs(out, doc)
    assert (out / "SITE_LAYER.json").is_file()


def test_unknown_cofactor_synonym_is_unresolved(tmp_path):
    path, manifest, annotations = inputs(tmp_path)
    annotations["declared_cofactors"] = [{"name": "zinc ion"}]
    doc = analyze(manifest, path, annotations)
    assert doc["cofactors"][0]["state"] == "unresolved"


# --- Structures built at test time for the two fixes below -------------------------------
# Every coordinate here is synthetic. Distances are chosen far from the proximity cutoff so
# that the tests do not depend on rounding.

def _atom(serial, name, resname, chain, seq, xyz, element, record="ATOM"):
    x, y, z = xyz
    return (f"{record:<6}{serial:>5} {name:<4} {resname:>3} {chain}{seq:>4}    "
            f"{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00 20.00          {element:>2}\n")


def _write(tmp_path, residues, hets=(), name="model.pdb"):
    """residues: (seq, resname, record, origin); hets: (resname, chain, seq, xyz, element)."""
    lines, serial = [], 0
    for seq, resname, record, (x, y, z) in residues:
        for atom, dx, element in (("N", -1.2, "N"), ("CA", 0.0, "C"), ("C", 1.3, "C"), ("O", 2.1, "O")):
            serial += 1
            lines.append(_atom(serial, atom, resname, "A", seq, (x + dx, y, z), element, record))
    for resname, chain, seq, xyz, element in hets:
        serial += 1
        lines.append(_atom(serial, resname[:2] if len(resname) <= 2 else "C1", resname, chain, seq, xyz, element, "HETATM"))
    path = tmp_path / name
    path.write_text("".join(lines) + "TER\nEND\n")
    return path


def _manifest(path, rows):
    """rows: (sequence_index, auth_seq_id, one_letter, component); StructQC's residue record."""
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return {"subject": {"id": "SYN"}, "coordinate": {"sha256": digest}, "residues": [
        {"chain_id": "A", "auth_seq_id": seq, "insertion_code": "", "one_letter": letter,
         "chemical_component_id": component, "sequence_index": index}
        for index, seq, letter, component in rows]}


SITES = [{"position": 1, "type": "active_site", "role": "nucleophile", "expected_residues": ["S", "C"]},
         {"position": 2, "type": "active_site", "role": "acid_base", "expected_residues": ["H"]}]
CHAIN = [(1, "SER", "ATOM", (0.0, 0.0, 0.0)), (2, "HIS", "ATOM", (3.8, 0.0, 0.0)),
         (3, "GLY", "ATOM", (7.6, 0.0, 0.0))]
ROWS = [(1, 1, "S", "SER"), (2, 2, "H", "HIS"), (3, 3, "G", "GLY")]
OLD_COFACTOR_KEYS = {"name", "component_id", "chebi", "state", "detail"}


def test_cofactor_found_only_far_from_the_site_is_flagged_elsewhere(tmp_path):
    path = _write(tmp_path, CHAIN, hets=[("ZN", "A", 101, (0.0, 40.0, 0.0), "ZN")])
    doc = analyze(_manifest(path, ROWS), path, {"sites": SITES, "declared_cofactors": [
        {"name": "zinc", "component_id": "ZN"}]})
    call = doc["cofactors"][0]
    assert call["state"] == "observed_match"  # the existing state is kept
    assert call["site_proximity"] == "elsewhere_in_file"
    assert call["nearest_site_distance_A"] > 30
    assert call["nearest_site_position"] == 1
    assert call["nearest_copy"] == {"component_id": "ZN", "chain_id": "A", "auth_seq_id": 101}
    assert call["site_proximity_cutoff_A"] == 6.0


def test_cofactor_next_to_a_site_residue_keeps_the_old_entry_exactly(tmp_path):
    path = _write(tmp_path, CHAIN, hets=[("ZN", "A", 101, (0.0, 2.0, 0.0), "ZN")])
    doc = analyze(_manifest(path, ROWS), path, {"sites": SITES, "declared_cofactors": [
        {"name": "zinc", "component_id": "ZN"}]})
    assert set(doc["cofactors"][0]) == OLD_COFACTOR_KEYS
    assert doc["cofactors"][0]["state"] == "observed_match"


def test_one_copy_near_the_site_is_enough(tmp_path):
    path = _write(tmp_path, CHAIN, hets=[("ZN", "A", 101, (0.0, 45.0, 0.0), "ZN"),
                                         ("ZN", "B", 101, (3.8, 2.2, 0.0), "ZN")])
    doc = analyze(_manifest(path, ROWS), path, {"sites": SITES, "declared_cofactors": [
        {"name": "zinc", "component_id": "ZN"}]})
    assert set(doc["cofactors"][0]) == OLD_COFACTOR_KEYS


def test_chebi_mapped_cofactor_far_from_the_site_is_flagged(tmp_path):
    path = _write(tmp_path, CHAIN, hets=[("MG", "A", 201, (30.0, 30.0, 0.0), "MG")])
    doc = analyze(_manifest(path, ROWS), path, {"sites": SITES, "declared_cofactors": [
        {"name": "Mg(2+)", "chebi": "CHEBI:18420"}]}, component_map={"CHEBI:18420": ["MG"]})
    assert doc["cofactors"][0]["state"] == "observed_match"
    assert doc["cofactors"][0]["site_proximity"] == "elsewhere_in_file"


def test_cofactor_with_no_site_residue_in_the_coordinates_is_not_evaluable(tmp_path):
    path = _write(tmp_path, CHAIN, hets=[("ZN", "A", 101, (0.0, 2.0, 0.0), "ZN")])
    unmapped = _manifest(path, [(None, 1, "S", "SER"), (None, 2, "H", "HIS"), (None, 3, "G", "GLY")])
    doc = analyze(unmapped, path, {"sites": SITES, "declared_cofactors": [{"name": "zinc", "component_id": "ZN"}]})
    assert {s["state"] for s in doc["sites"]} == {"unresolved_mapping"}
    call = doc["cofactors"][0]
    assert call["state"] == "observed_match"
    assert call["site_proximity"] == "not_evaluable"
    assert "nearest_site_distance_A" not in call


def test_absent_and_unmapped_cofactors_are_unchanged(tmp_path):
    path = _write(tmp_path, CHAIN, hets=[("ZN", "A", 101, (0.0, 40.0, 0.0), "ZN")])
    doc = analyze(_manifest(path, ROWS), path, {"sites": SITES, "declared_cofactors": [
        {"name": "iron", "component_id": "FE"}, {"name": "zinc ion"}]})
    assert [c["state"] for c in doc["cofactors"]] == ["not_observed", "unresolved"]
    assert all(set(c) == OLD_COFACTOR_KEYS for c in doc["cofactors"])


def test_modified_residue_at_a_site_is_read_not_reported_absent(tmp_path):
    # Phosphoserine written as HETATM and mapped by StructQC to its parent letter S.
    chain = [(1, "SEP", "HETATM", (0.0, 0.0, 0.0))] + CHAIN[1:]
    path = _write(tmp_path, chain)
    doc = analyze(_manifest(path, [(1, 1, "S", "SEP")] + ROWS[1:]), path, {"sites": SITES})
    site = doc["sites"][0]
    assert site["state"] == "role_compatible"
    assert site["observed_residue"] == "S"
    assert site["modified_component_id"] == "SEP"
    assert "modified residue SEP" in site["detail"]
    assert (site["chain_id"], site["auth_seq_id"]) == ("A", 1)
    assert all(h["auth_seq_id"] != 1 for h in site["nearest_heteroatoms"])  # not its own neighbour
    assert doc["site_geometry"]["pair_count"] == 1
    # It is still listed among the file's non-polymer groups, as before.
    assert [h["component_id"] for h in doc["observed_heteroatoms"]] == ["SEP"]


def test_selenomethionine_at_a_site_is_compared_as_its_parent(tmp_path):
    chain = [(1, "MSE", "HETATM", (0.0, 0.0, 0.0))] + CHAIN[1:]
    path = _write(tmp_path, chain)
    doc = analyze(_manifest(path, [(1, 1, "M", "MSE")] + ROWS[1:]), path, {"sites": SITES})
    assert doc["sites"][0]["state"] == "role_mismatch"  # M is not one of S, C
    assert doc["sites"][0]["modified_component_id"] == "MSE"


def test_mapped_non_polymer_group_without_backbone_stays_missing(tmp_path):
    path = _write(tmp_path, CHAIN[1:], hets=[("SEP", "A", 1, (0.0, 0.0, 0.0), "P")])
    doc = analyze(_manifest(path, ROWS), path, {"sites": SITES})
    assert doc["sites"][0]["state"] == "missing_coordinates"
    assert "modified_component_id" not in doc["sites"][0]


def test_ordinary_residue_wins_over_a_group_with_the_same_number(tmp_path):
    path = _write(tmp_path, CHAIN, hets=[("ZN", "A", 1, (0.0, 2.0, 0.0), "ZN")])
    doc = analyze(_manifest(path, ROWS), path, {"sites": SITES})
    assert doc["sites"][0]["state"] == "role_compatible"
    assert "modified_component_id" not in doc["sites"][0]


def test_modified_residue_left_unmapped_by_structqc_stays_unresolved(tmp_path):
    # StructQC normalises only MSE, SEP, TPO, PTR and HYP; anything else (here CSD) has no
    # sequence position, and that stays an unresolved mapping.
    chain = [(1, "CSD", "HETATM", (0.0, 0.0, 0.0))] + CHAIN[1:]
    path = _write(tmp_path, chain)
    doc = analyze(_manifest(path, ROWS[1:]), path, {"sites": SITES})
    assert doc["sites"][0]["state"] == "unresolved_mapping"


def test_site_residue_table_and_layer_carry_the_modified_residue(tmp_path):
    chain = [(1, "SEP", "HETATM", (0.0, 0.0, 0.0))] + CHAIN[1:]
    path = _write(tmp_path, chain)
    doc = analyze(_manifest(path, [(1, 1, "S", "SEP")] + ROWS[1:]), path, {"sites": SITES})
    out = tmp_path / "out"; write_outputs(out, doc)
    table = (out / "SITE_RESIDUES.tsv").read_text().splitlines()
    assert table[0].split("\t") == ["position", "type", "role", "state", "observed_residue", "chain_id",
                                    "auth_seq_id", "insertion_code", "detail"]
    assert "modified residue SEP" in table[1]
    layer = __import__("json").loads((out / "SITE_LAYER.json").read_text())
    assert [r["auth_seq_id"] for r in layer["records"]] == [1, 2]
