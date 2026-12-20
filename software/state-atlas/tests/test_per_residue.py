from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pytest

from state_atlas.core import InputError
from state_atlas.per_residue import per_residue_deviation, write_per_residue_outputs


ONE_TO_THREE = {
    "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS",
    "I": "ILE", "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN",
    "R": "ARG", "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
}
REF_FIRST = "ACDEFGHIKLMNPQRSTVWY"   # 20 distinct residues
REF_SECOND = "WVYTSRQPNMLKIHGFEDCA"  # reversed, so the two halves are not a tandem repeat
REFERENCE = REF_FIRST + REF_SECOND    # 40 residues, each half uniquely alignable


def write_pdb(path: Path, residues, coords, *, chain="A", start_auth=1, bfactors=None):
    """Write a CA-only PDB chain; residues is a one-letter string."""
    lines = []
    for index, (letter, (x, y, z)) in enumerate(zip(residues, coords)):
        auth = start_auth + index
        bfac = 20.00 if bfactors is None else bfactors[index]
        lines.append(
            f"ATOM  {index + 1:5d}  CA  {ONE_TO_THREE[letter]} {chain}{auth:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfac:6.2f}           C"
        )
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def manifest_for(path: Path):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return {"subject": {"id": path.stem}, "coordinate": {"sha256": digest}}


def line_coords(n, *, start=0.0, step=3.8, offset=(0.0, 0.0, 0.0)):
    return [(start + i * step + offset[0], offset[1], offset[2]) for i in range(n)]


def shape_coords(n):
    """A non-colinear backbone so a single-residue outlier cannot lever the fit."""
    return [(3.8 * i, 4.0 * np.sin(i * 0.9), 4.0 * np.cos(i * 0.9)) for i in range(n)]


def test_offset_numbering_is_resolved_by_alignment(tmp_path):
    # Query covers reference positions 6..25 but is auth-numbered from 101.
    sub = REFERENCE[5:25]
    coords = line_coords(len(sub))
    query = tmp_path / "query.pdb"; against = tmp_path / "against.pdb"
    write_pdb(query, sub, coords, start_auth=101)
    write_pdb(against, sub, coords, start_auth=1)
    document = per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A",
    )
    by_position = {row["uniprot_position"]: row for row in document["per_residue"]}
    assert set(by_position) == set(range(6, 26))
    # Reference position 6 maps to query auth 101 and against auth 1, despite the offset.
    assert by_position[6]["query_auth_seq_id"] == 101
    assert by_position[6]["against_auth_seq_id"] == 1
    assert document["superposition"]["rmsd_A"] == pytest.approx(0.0, abs=1e-6)
    assert all(row["ca_deviation_A"] == pytest.approx(0.0, abs=1e-6) for row in document["per_residue"])


def test_substitution_is_flagged_and_excluded_from_interpretation(tmp_path):
    sub = list(REFERENCE[:20])
    against_seq = sub.copy()
    against_seq[10] = "W" if sub[10] != "W" else "A"  # force an identity change at ref position 11
    coords = line_coords(20)
    moved = [list(c) for c in coords]
    moved[10][1] += 5.0  # large displacement at the substituted position
    query = tmp_path / "q.pdb"; against = tmp_path / "a.pdb"
    write_pdb(query, "".join(sub), coords, start_auth=1)
    write_pdb(against, "".join(against_seq), moved, start_auth=1)
    document = per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A",
        noise_copies=[(against, "A"), (query, "A")],
    )
    row = {r["uniprot_position"]: r for r in document["per_residue"]}[11]
    assert row["substituted"] is True
    assert row["aa_query"] != row["aa_against"]
    # Even a large deviation at a substituted site is not interpretable as conformation.
    assert row["interpretable"] is False
    assert any(s["uniprot_position"] == 11 for s in document["substitutions"]["positions"])


def test_domain_restricted_superposition_exposes_a_rigid_body_swing(tmp_path):
    # Domain 1 = ref positions 1..20, domain 2 = 21..40. The query rotates domain 2
    # as a rigid body about the hinge; domain 1 is unchanged.
    coords = np.array(line_coords(40, step=3.8), dtype=float)
    # place domain 2 on a separate axis so a rotation is a real motion
    for i in range(20, 40):
        coords[i] = [20.0 + (i - 20) * 1.0, 10.0, 0.0]
    rotated = coords.copy()
    theta = np.deg2rad(25.0)
    rot = np.array([[np.cos(theta), -np.sin(theta), 0], [np.sin(theta), np.cos(theta), 0], [0, 0, 1]])
    hinge = coords[19]
    for i in range(20, 40):
        rotated[i] = (coords[i] - hinge) @ rot.T + hinge
    query = tmp_path / "q.pdb"; against = tmp_path / "a.pdb"
    write_pdb(query, REFERENCE, [tuple(c) for c in rotated], start_auth=1)
    write_pdb(against, REFERENCE, [tuple(c) for c in coords], start_auth=1)
    full = per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A",
    )
    restricted = per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A",
        domain_range="1-20",
    )
    full_rows = {r["uniprot_position"]: r for r in full["per_residue"]}
    rest_rows = {r["uniprot_position"]: r for r in restricted["per_residue"]}
    # Whole-structure fit smears the swing into domain 1 (nonzero there).
    assert full_rows[5]["ca_deviation_A"] > 0.1
    # Domain-restricted fit pins domain 1 (near zero) and exposes the domain-2 swing.
    assert rest_rows[5]["ca_deviation_A"] == pytest.approx(0.0, abs=1e-3)
    assert rest_rows[30]["ca_deviation_A"] > full_rows[30]["ca_deviation_A"]
    assert rest_rows[5]["in_superposition_domain"] is True
    assert rest_rows[30]["in_superposition_domain"] is False


def test_noise_floor_sets_the_interpretability_threshold(tmp_path):
    coords = shape_coords(20)
    rng = np.random.default_rng(0)
    copies = []
    for name in ("B", "C", "D"):
        jitter = [(x + rng.normal(0, 0.03), y + rng.normal(0, 0.03), z + rng.normal(0, 0.03))
                  for (x, y, z) in coords]
        path = tmp_path / f"copy_{name}.pdb"
        write_pdb(path, REFERENCE[:20], jitter, chain=name, start_auth=1)
        copies.append((path, name))
    # Query that differs from the against only by a single large displacement.
    against = tmp_path / "against.pdb"
    write_pdb(against, REFERENCE[:20], coords, start_auth=1)
    query_coords = [list(c) for c in coords]
    query_coords[7][2] += 3.0  # clearly above a 0.03 A jitter floor
    query = tmp_path / "query.pdb"
    write_pdb(query, REFERENCE[:20], [tuple(c) for c in query_coords], start_auth=1)
    document = per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A",
        noise_copies=copies,
    )
    noise = document["noise_floor"]
    assert noise is not None
    assert noise["n"] > 0
    assert len(noise["source_pairs"]) == 3  # three pairwise comparisons from three copies
    assert document["interpretation_threshold_A"] == noise["p99_A"]
    assert noise["p99_A"] < 1.0  # the jitter floor is small
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    assert rows[8]["above_noise_floor"] is True  # the planted 3 A move clears the floor
    assert rows[8]["interpretable"] is True
    # Not everything is above the floor: residues at jitter scale are not interpretable.
    assert any(r["above_noise_floor"] is False for r in document["per_residue"])


def test_noise_floor_requires_two_copies(tmp_path):
    coords = line_coords(20)
    path = tmp_path / "one.pdb"
    write_pdb(path, REFERENCE[:20], coords, start_auth=1)
    with pytest.raises(InputError, match="at least two copies"):
        per_residue_deviation(
            manifest_for(path), REFERENCE,
            query_path=path, query_chain="A", against_path=path, against_chain="A",
            noise_copies=[(path, "A")],
        )


def test_manifest_checksum_mismatch_is_rejected(tmp_path):
    coords = line_coords(20)
    path = tmp_path / "s.pdb"
    write_pdb(path, REFERENCE[:20], coords, start_auth=1)
    bad = {"subject": {"id": "s"}, "coordinate": {"sha256": "0" * 64}}
    with pytest.raises(InputError, match="checksum does not match"):
        per_residue_deviation(
            bad, REFERENCE, query_path=path, query_chain="A",
            against_path=path, against_chain="A",
        )


def test_outputs_are_written_and_deterministic(tmp_path):
    coords = line_coords(20)
    moved = [list(c) for c in coords]; moved[5][1] += 1.0
    query = tmp_path / "q.pdb"; against = tmp_path / "a.pdb"
    write_pdb(query, REFERENCE[:20], coords, start_auth=1)
    write_pdb(against, REFERENCE[:20], [tuple(c) for c in moved], start_auth=1)
    document = per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A",
    )
    out = tmp_path / "out"
    written = write_per_residue_outputs(out, document)
    names = {p.name for p in written}
    assert names == {"PER_RESIDUE_DEVIATION.json", "PER_RESIDUE_DEVIATION.tsv",
                     "TOP_DEVIATIONS.tsv", "RUN_MANIFEST.json"}
    first = (out / "PER_RESIDUE_DEVIATION.json").read_text()
    write_per_residue_outputs(out, document)
    assert (out / "PER_RESIDUE_DEVIATION.json").read_text() == first
    header = (out / "PER_RESIDUE_DEVIATION.tsv").read_text().splitlines()[0]
    assert header.split("\t")[0] == "uniprot_position"
