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
        # The planted 3 A single-residue jump (and this synthetic backbone's ~5 A CA-CA spacing)
        # would be read as broken bonds; the terminus filter is tested separately on physical chains.
        terminus_window=0,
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


# --- multi-range domain fit and per-position floor -------------------------------------

import json

from state_atlas.cli import main as cli_main


def _pair(tmp_path, *, query_edit=None, n=40):
    """A query / against pair on the same non-colinear backbone; query_edit(list) mutates the query."""
    coords = [list(c) for c in shape_coords(n)]
    query_coords = [list(c) for c in coords]
    if query_edit is not None:
        query_edit(query_coords)
    query = tmp_path / "query.pdb"; against = tmp_path / "against.pdb"
    write_pdb(query, REFERENCE[:n], [tuple(c) for c in query_coords], start_auth=1)
    write_pdb(against, REFERENCE[:n], [tuple(c) for c in coords], start_auth=1)
    return query, against


def _copies(tmp_path, *, quiet=0.0, floppy=(), floppy_shift=3.0, jitter_only_at=None, n=40, length=None):
    """Two copies of the backbone. `floppy` positions (1-based) are shifted by `floppy_shift` A in the
    second copy; `quiet` is per-coordinate gaussian jitter on every other position of the second copy;
    positions in `jitter_only_at` are left exactly equal across copies. `length` truncates copy 2."""
    coords = [list(c) for c in shape_coords(n)]
    rng = np.random.default_rng(7)
    second = []
    for index, c in enumerate(coords):
        position = index + 1
        d = [0.0, 0.0, 0.0]
        if position in floppy:
            d = [0.0, floppy_shift, 0.0]
        elif jitter_only_at is None or position not in jitter_only_at:
            d = list(rng.normal(0, quiet, 3)) if quiet else d
        second.append([c[0] + d[0], c[1] + d[1], c[2] + d[2]])
    first = tmp_path / "copy1.pdb"; other = tmp_path / "copy2.pdb"
    write_pdb(first, REFERENCE[:n], [tuple(c) for c in coords], chain="A", start_auth=1)
    keep = length or n
    write_pdb(other, REFERENCE[:keep], [tuple(c) for c in second[:keep]], chain="B", start_auth=1)
    return [(first, "A"), (other, "B")]


def _run(query, against, terminus_window=0, **kwargs):
    # terminus_window defaults to 0 here: these fixtures use a synthetic backbone with ~5 A CA-CA spacing
    # and plant single-residue jumps, which the break detector would correctly read as broken bonds.
    return per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A",
        terminus_window=terminus_window, **kwargs)


def test_multi_range_domain_is_parsed_sorted_and_recorded(tmp_path):
    query, against = _pair(tmp_path)
    document = _run(query, against, domain_range="21-30,1-10")  # given out of order
    sup = document["superposition"]
    assert sup["ranges"] == [[1, 10], [21, 30]]
    assert sup["domain"] == "uniprot 1-10,21-30"
    assert sup["residues_used"] == 20
    assert sup["uniprot_start"] is None and sup["uniprot_end"] is None  # not one contiguous range
    in_domain = {r["uniprot_position"] for r in document["per_residue"] if r["in_superposition_domain"]}
    assert in_domain == set(range(1, 11)) | set(range(21, 31))


def test_single_range_is_backward_compatible(tmp_path):
    query, against = _pair(tmp_path)
    as_text = _run(query, against, domain_range="5-30")["superposition"]
    as_tuple = _run(query, against, domain_range=(5, 30))["superposition"]
    assert as_text == as_tuple
    assert as_text["ranges"] == [[5, 30]]
    assert as_text["domain"] == "uniprot 5-30"
    assert (as_text["uniprot_start"], as_text["uniprot_end"]) == (5, 30)


@pytest.mark.parametrize("text, message", [
    ("1-10,10-20", "overlap"),
    ("1-10,5-8", "overlap"),
    ("1-10,", "empty segment"),
    (",1-10", "empty segment"),
    ("10-1", "precedes"),
    ("a-b", "START-END"),
    ("1-10-20", "START-END"),
    ("", "empty segment"),
])
def test_invalid_domain_ranges_are_input_errors(tmp_path, text, message):
    query, against = _pair(tmp_path)
    with pytest.raises(InputError, match=message):
        _run(query, against, domain_range=text)


def test_multi_range_fit_excludes_a_moving_loop(tmp_path):
    # Positions 15-20 are a loop displaced 6 A in the query; the rest is identical.
    def move_loop(q):
        for index in range(14, 20):
            q[index][1] += 6.0
    query, against = _pair(tmp_path, query_edit=move_loop)
    everything = _run(query, against, domain_range="1-40")
    core_only = _run(query, against, domain_range="1-14,21-40")
    assert core_only["superposition"]["rmsd_A"] == pytest.approx(0.0, abs=1e-5)
    assert everything["superposition"]["rmsd_A"] > 0.5  # the loop drags the all-residue fit
    rows = {r["uniprot_position"]: r for r in core_only["per_residue"]}
    assert all(rows[p]["ca_deviation_A"] == pytest.approx(6.0, abs=1e-4) for p in range(15, 21))
    assert all(rows[p]["in_superposition_domain"] is False for p in range(15, 21))
    assert all(rows[p]["ca_deviation_A"] == pytest.approx(0.0, abs=1e-5) for p in (1, 14, 21, 40))
    smeared = {r["uniprot_position"]: r for r in everything["per_residue"]}
    assert smeared[30]["ca_deviation_A"] > 0.1  # without the exclusion, rigid core residues look like they moved


def test_noise_floor_statistics_use_the_ranges_but_per_position_values_cover_excluded_residues(tmp_path):
    query, against = _pair(tmp_path)
    copies = _copies(tmp_path, quiet=0.1, floppy=(16, 17, 18))
    document = _run(query, against, domain_range="1-14,21-40", noise_copies=copies, floor_mode="per-position")
    noise = document["noise_floor"]
    assert noise["domain_restricted"] is True
    assert noise["n"] == 34  # 14 + 20 positions: the excluded loop is not in the pooled statistics
    assert "16" not in noise["per_position_max_A"]  # existing field keeps its meaning
    policy = document["floor_policy"]
    assert policy["statistics_positions"] == "superposition_ranges"
    assert policy["per_position_values_cover"] == "all_positions_shared_by_a_copy_pair"
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    assert rows[17]["noise_floor_position_A"] is not None and rows[17]["noise_floor_position_A"] > 1.0
    assert rows[17]["noise_floor_basis"] == "per_position"  # excluded from the fit, still has its own floor


def test_global_mode_is_the_default_and_unchanged(tmp_path):
    query, against = _pair(tmp_path)
    copies = _copies(tmp_path, quiet=0.1)
    default = _run(query, against, noise_copies=copies)
    explicit = _run(query, against, noise_copies=copies, floor_mode="global")
    assert default == explicit
    p99 = default["noise_floor"]["p99_A"]
    assert default["floor_policy"]["mode"] == "global"
    assert default["interpretation_threshold_A"] == p99
    assert {r["noise_floor_basis"] for r in default["per_residue"]} == {"global_p99"}
    assert {r["noise_floor_threshold_A"] for r in default["per_residue"]} == {p99}
    assert default["floor_policy"]["lower_bound_A"] is None


def test_per_position_floor_catches_motion_that_a_floppy_loop_hides_from_global_p99(tmp_path):
    # Copies disagree by 3 A at three floppy positions and by ~0.05 A elsewhere, which pushes the
    # pooled p99 up to the floppy scale. A real 1.2 A move at position 30 is below that p99.
    def move(q):
        q[29][2] += 1.2
    query, against = _pair(tmp_path, query_edit=move)
    copies = _copies(tmp_path, quiet=0.03, floppy=(5, 6, 7))
    global_doc = _run(query, against, noise_copies=copies, floor_mode="global")
    per_doc = _run(query, against, noise_copies=copies, floor_mode="per-position")
    g = {r["uniprot_position"]: r for r in global_doc["per_residue"]}[30]
    p = {r["uniprot_position"]: r for r in per_doc["per_residue"]}[30]
    assert g["ca_deviation_A"] > 0.9
    assert g["ca_deviation_A"] < global_doc["noise_floor"]["p99_A"]
    assert g["above_noise_floor"] is False and g["interpretable"] is False
    assert p["noise_floor_basis"] == "per_position"
    assert p["noise_floor_threshold_A"] < g["noise_floor_threshold_A"]
    assert p["above_noise_floor"] is True and p["interpretable"] is True
    # The floppy positions are held to their own large floor and are not flagged for ordinary jitter.
    rows = {r["uniprot_position"]: r for r in per_doc["per_residue"]}
    assert all(rows[q]["noise_floor_position_A"] > 2.0 for q in (5, 6, 7))
    assert per_doc["interpretation_threshold_A"] is None  # no single threshold exists in this mode


def test_per_position_floor_does_not_flag_everything_when_copies_agree_by_chance(tmp_path):
    # Position 12 happens to be identical in both copies, so its raw copy-to-copy deviation is far below
    # typical (only the superposition residual is left), while the other positions differ
    # by ~0.2 A per axis. The query differs from the against by ~0.03 A of jitter everywhere and by an
    # extra 0.25 A at position 12: above that position's raw floor, below the typical floor. A rule
    # using the raw per-position copy difference alone would flag position 12 (and, with a floor near
    # zero, nearly everything); the floor-RMSD lower bound must not.
    rng = np.random.default_rng(11)
    def edit(q):
        for c in q:
            for axis in range(3):
                c[axis] += rng.normal(0, 0.03)
        q[11][2] += 0.25
    query, against = _pair(tmp_path, query_edit=edit)
    copies = _copies(tmp_path, quiet=0.2, jitter_only_at={12})
    document = _run(query, against, noise_copies=copies, floor_mode="per-position")
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    row = rows[12]
    assert row["noise_floor_position_A"] < 0.5 * document["noise_floor"]["rmsd_A"]  # copies agree unusually well here
    assert row["ca_deviation_A"] > row["noise_floor_position_A"]  # a raw-only rule would flag it
    assert row["ca_deviation_A"] < document["noise_floor"]["rmsd_A"]
    assert row["noise_floor_threshold_A"] == pytest.approx(document["noise_floor"]["rmsd_A"])
    assert row["above_noise_floor"] is False
    assert not any(r["above_noise_floor"] for r in document["per_residue"])
    assert document["floor_policy"]["lower_bound_basis"] == "floor_rmsd"


def test_position_without_a_copy_value_falls_back_to_global_p99_explicitly(tmp_path):
    query, against = _pair(tmp_path)
    copies = _copies(tmp_path, quiet=0.1, length=30)  # copy 2 stops at position 30
    document = _run(query, against, noise_copies=copies, floor_mode="per-position")
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    p99 = document["noise_floor"]["p99_A"]
    for position in range(31, 41):
        assert rows[position]["noise_floor_position_A"] is None
        assert rows[position]["noise_floor_basis"] == "global_p99_fallback"
        assert rows[position]["noise_floor_threshold_A"] == p99
    assert rows[10]["noise_floor_basis"] == "per_position"
    assert document["floor_policy"]["positions_without_floor_value"] == 10
    assert document["floor_policy"]["fallback_threshold_A"] == p99


def test_floor_mode_errors(tmp_path):
    query, against = _pair(tmp_path)
    with pytest.raises(InputError, match="floor mode must be one of"):
        _run(query, against, floor_mode="local")
    with pytest.raises(InputError, match="requires at least two noise copies"):
        _run(query, against, floor_mode="per-position")


def test_no_noise_copies_leaves_the_new_fields_empty(tmp_path):
    query, against = _pair(tmp_path)
    document = _run(query, against)
    assert document["floor_policy"]["applied"] is False
    assert all(r["noise_floor_basis"] is None and r["noise_floor_threshold_A"] is None
               for r in document["per_residue"])
    assert all(r["above_noise_floor"] is None and r["interpretable"] is None for r in document["per_residue"])


def test_floor_mode_and_ranges_are_recorded_in_tsv_json_and_manifest(tmp_path):
    query, against = _pair(tmp_path)
    copies = _copies(tmp_path, quiet=0.1)
    document = _run(query, against, domain_range="1-14,21-40", noise_copies=copies, floor_mode="per-position")
    out = tmp_path / "out"
    write_per_residue_outputs(out, document)
    header = (out / "PER_RESIDUE_DEVIATION.tsv").read_text().splitlines()[0].split("\t")
    assert header[:15] == ["uniprot_position", "query_auth_seq_id", "query_insertion_code",
                           "against_auth_seq_id", "against_insertion_code", "aa_reference", "aa_query",
                           "aa_against", "substituted", "in_superposition_domain", "ca_deviation_A",
                           "b_factor_query", "b_factor_against", "above_noise_floor", "interpretable"]
    assert header[15:] == ["noise_floor_position_A", "noise_floor_threshold_A", "noise_floor_basis",
                           "noise_floor_source", "noise_floor_same_crystal_A", "noise_floor_cross_crystal_A",
                           "interpretability_reason"]
    first_row = (out / "PER_RESIDUE_DEVIATION.tsv").read_text().splitlines()[1].split("\t")
    assert first_row[header.index("noise_floor_basis")] in {"per_position", "global_p99_fallback"}
    assert first_row[header.index("noise_floor_source")] == "same_crystal"
    assert "\r" not in (out / "PER_RESIDUE_DEVIATION.tsv").read_text()
    run = json.loads((out / "RUN_MANIFEST.json").read_text())
    assert run["parameters"]["floor_policy"]["mode"] == "per-position"
    assert run["parameters"]["superposition"]["ranges"] == [[1, 14], [21, 40]]
    assert run["parameters"]["floor_policy"]["statistics_positions"] == "superposition_ranges"
    full = json.loads((out / "PER_RESIDUE_DEVIATION.json").read_text())
    assert full["floor_policy"] == document["floor_policy"]
    first = (out / "PER_RESIDUE_DEVIATION.json").read_text()
    write_per_residue_outputs(out, document)
    assert (out / "PER_RESIDUE_DEVIATION.json").read_text() == first  # still deterministic


def test_cli_accepts_multi_range_and_floor_mode(tmp_path, capsys):
    query, against = _pair(tmp_path)
    copies = _copies(tmp_path, quiet=0.1)
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps(manifest_for(query)), encoding="utf-8")
    reference = tmp_path / "ref.fasta"
    reference.write_text(">ref\n" + REFERENCE + "\n", encoding="utf-8")
    copy1 = copies[0][0]; copy2 = copies[1][0]
    out = tmp_path / "cli-out"
    base = ["per-residue", "--manifest", str(manifest), "--reference-sequence", str(reference),
            "--structure", str(query), "--chain", "A", "--against", str(against), "--against-chain", "A",
            "--domain-range", "1-14,21-40", "--noise-copy", f"{copy1}:A", "--noise-copy", f"{copy2}:B"]
    assert cli_main(base + ["--floor-mode", "per-position", "--out", str(out)]) == 0
    document = json.loads((out / "PER_RESIDUE_DEVIATION.json").read_text())
    assert document["floor_policy"]["mode"] == "per-position"
    assert document["superposition"]["ranges"] == [[1, 14], [21, 40]]
    default_out = tmp_path / "cli-default"
    assert cli_main(base + ["--out", str(default_out)]) == 0
    assert json.loads((default_out / "PER_RESIDUE_DEVIATION.json").read_text())["floor_policy"]["mode"] == "global"
    # An invalid range is a clean input error (exit 2), not a traceback.
    bad = base.copy(); bad[bad.index("1-14,21-40")] = "1-10,10-20"
    assert cli_main(bad + ["--out", str(tmp_path / "cli-bad")]) == 2
    capsys.readouterr()


# --- cross-crystal reference floor and terminus filter ---------------------------------

import math


def helix_coords(n, *, jitter=0.0, seed=0):
    """An alpha-helix-like backbone with ~3.8 A consecutive CA spacing (physical, unlike shape_coords)."""
    rng = np.random.default_rng(seed)
    out = []
    for i in range(n):
        x, y, z = 1.5 * i, 2.3 * math.cos(math.radians(100) * i), 2.3 * math.sin(math.radians(100) * i)
        if jitter:
            x, y, z = x + rng.normal(0, jitter), y + rng.normal(0, jitter), z + rng.normal(0, jitter)
        out.append([x, y, z])
    return out


def _phys_pair(tmp_path, *, query_edit=None, n=40, drop=()):
    """Query/against pair on a physical helix; `drop` removes 1-based positions from the QUERY only."""
    coords = helix_coords(n)
    query_coords = [list(c) for c in coords]
    if query_edit is not None:
        query_edit(query_coords)
    keep = [i for i in range(n) if (i + 1) not in set(drop)]
    query = tmp_path / "pq.pdb"; against = tmp_path / "pa.pdb"
    write_pdb(query, "".join(REFERENCE[i] for i in keep), [tuple(query_coords[i]) for i in keep], start_auth=1)
    write_pdb(against, REFERENCE[:n], [tuple(c) for c in coords], start_auth=1)
    return query, against


def _jittered(tmp_path, name, *, jitter, seed, chain="A", n=40):
    path = tmp_path / f"{name}.pdb"
    write_pdb(path, REFERENCE[:n], [tuple(c) for c in helix_coords(n, jitter=jitter, seed=seed)],
              chain=chain, start_auth=1)
    return path


def test_physical_fixture_has_peptide_bond_spacing():
    c = np.asarray(helix_coords(40))
    spacing = np.linalg.norm(np.diff(c, axis=0), axis=1)
    assert spacing.min() > 3.6 and spacing.max() < 4.0


def test_terminus_filter_marks_chain_ends_with_reasons(tmp_path):
    query, against = _phys_pair(tmp_path)
    document = _run(query, against, terminus_window=2)
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    for position in (1, 2, 39, 40):
        assert rows[position]["interpretable"] is False  # even with no noise floor supplied
        assert rows[position]["interpretability_reason"] == "near_terminus_query;near_terminus_against"
    for position in (3, 20, 38):
        assert rows[position]["interpretable"] is None and rows[position]["interpretability_reason"] is None
    record = document["terminus_filter"]
    assert record["window_residues"] == 2 and record["enabled"] is True
    assert record["query_segments"] == [[1, 40]] and record["against_segments"] == [[1, 40]]
    assert record["positions_affected"] == 4


def test_terminus_window_is_configurable_and_can_be_disabled(tmp_path):
    query, against = _phys_pair(tmp_path)
    three = _run(query, against, terminus_window=3)
    assert {r["uniprot_position"] for r in three["per_residue"] if r["interpretable"] is False} == {1, 2, 3, 38, 39, 40}
    off = _run(query, against, terminus_window=0)
    assert off["terminus_filter"]["enabled"] is False and off["terminus_filter"]["positions_affected"] == 0
    assert all(r["interpretable"] is None and r["interpretability_reason"] is None for r in off["per_residue"])
    # The default is on, and is 2.
    default = per_residue_deviation(
        manifest_for(query), REFERENCE, query_path=query, query_chain="A", against_path=against, against_chain="A")
    assert default["terminus_filter"]["window_residues"] == 2
    assert default["terminus_filter"]["positions_affected"] == 4


@pytest.mark.parametrize("bad", [-1, 1.5, "2", True])
def test_invalid_terminus_window_is_an_input_error(tmp_path, bad):
    query, against = _phys_pair(tmp_path)
    with pytest.raises(InputError, match="terminus window"):
        _run(query, against, terminus_window=bad)


def test_numbering_gap_is_a_chain_break_on_both_sides(tmp_path):
    # Positions 26-28 (R Q P) are missing from the query (a gap / cleavage); against is complete. These
    # residues are chosen so the alignment cannot slide the gap to an equally scoring place.
    query, against = _phys_pair(tmp_path, drop=(26, 27, 28))
    document = _run(query, against, terminus_window=2)
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    assert document["terminus_filter"]["query_segments"] == [[1, 25], [29, 40]]
    assert document["terminus_filter"]["against_segments"] == [[1, 40]]
    for position in (24, 25, 29, 30):
        assert rows[position]["interpretable"] is False
        assert rows[position]["interpretability_reason"] == "near_chain_break_query"
    assert rows[23]["interpretable"] is None and rows[31]["interpretable"] is None
    assert 26 not in rows and 27 not in rows and 28 not in rows  # absent from the model, not invented
    assert rows[1]["interpretability_reason"] == "near_terminus_query;near_terminus_against"


def test_long_ca_ca_distance_without_a_numbering_gap_is_a_chain_break(tmp_path):
    def pull_apart(q):  # residues 21+ translated 8 A away: consecutive numbering, no peptide bond
        for index in range(20, 40):
            q[index][1] += 8.0
    query, against = _phys_pair(tmp_path, query_edit=pull_apart)
    document = _run(query, against, terminus_window=2)
    assert document["terminus_filter"]["query_segments"] == [[1, 20], [21, 40]]
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    assert all(rows[p]["interpretability_reason"] == "near_chain_break_query" for p in (19, 20, 21, 22))


def test_free_terminus_swing_is_flagged_but_not_interpretable_while_real_interior_motion_is(tmp_path):
    # Residue 40 swings about residue 39 (bond length kept, so the chain stays bonded): a large CA
    # deviation at a free end. Residues 15-25 bend smoothly by up to 2 A (bonds stay ~3.8 A).
    def edit(q):
        pivot = np.asarray(q[38]); direction = np.asarray(q[39]) - pivot
        perpendicular = np.cross(direction, [0.0, 0.0, 1.0]); perpendicular /= np.linalg.norm(perpendicular)
        q[39] = list(pivot + 3.8 * perpendicular)
        for index in range(14, 25):
            q[index][1] += 2.0 * math.sin(math.pi * (index - 14) / 10)
    query, against = _phys_pair(tmp_path, query_edit=edit)
    copies = [(_jittered(tmp_path, "f1", jitter=0.03, seed=1), "A"), (_jittered(tmp_path, "f2", jitter=0.03, seed=2), "A")]
    document = _run(query, against, terminus_window=2, noise_copies=copies)
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    end = rows[40]
    assert end["ca_deviation_A"] > 3.0 and end["above_noise_floor"] is True
    assert end["interpretable"] is False and "near_terminus_query" in end["interpretability_reason"]
    middle = rows[20]
    assert middle["ca_deviation_A"] > 1.0 and middle["above_noise_floor"] is True
    assert middle["interpretable"] is True and middle["interpretability_reason"] is None
    # With the filter off, the free-end swing would have been called interpretable.
    unfiltered = _run(query, against, terminus_window=0, noise_copies=copies)
    assert {r["uniprot_position"]: r for r in unfiltered["per_residue"]}[40]["interpretable"] is True


def test_substituted_and_below_floor_reasons_are_recorded(tmp_path):
    coords = helix_coords(40)
    against_seq = list(REFERENCE[:40]); against_seq[19] = "W" if against_seq[19] != "W" else "A"
    query = tmp_path / "sq.pdb"; against = tmp_path / "sa.pdb"
    write_pdb(query, REFERENCE[:40], [tuple(c) for c in coords], start_auth=1)
    write_pdb(against, "".join(against_seq), [tuple(c) for c in coords], start_auth=1)
    copies = [(_jittered(tmp_path, "s1", jitter=0.05, seed=3), "A"), (_jittered(tmp_path, "s2", jitter=0.05, seed=4), "A")]
    document = _run(query, against, terminus_window=2, noise_copies=copies)
    rows = {r["uniprot_position"]: r for r in document["per_residue"]}
    assert rows[20]["interpretability_reason"] == "substituted;below_noise_floor"
    assert rows[10]["interpretability_reason"] == "below_noise_floor"
    assert rows[40]["interpretability_reason"] == "below_noise_floor;near_terminus_query;near_terminus_against"


# --- reference pair (cross-crystal floor) ---

def test_reference_pair_alone_gives_a_cross_crystal_floor_in_both_modes(tmp_path):
    query, against = _phys_pair(tmp_path)
    pair = ((_jittered(tmp_path, "r1", jitter=0.15, seed=5), "A"), (_jittered(tmp_path, "r2", jitter=0.15, seed=6), "A"))
    for mode in ("global", "per-position"):
        document = _run(query, against, reference_pairs=[pair], floor_mode=mode)
        assert document["noise_floor"] is None  # no same-crystal copies were supplied
        floor = document["reference_floor"]
        assert floor["floor_type"] == "cross_crystal" and len(floor["pairs"]) == 1
        assert floor["pairs"][0]["copies"] == ["r1.pdb:A", "r2.pdb:A"]
        assert [i["sha256"] for i in floor["inputs"]] == [sha(pair[0][0]), sha(pair[1][0])]
        policy = document["floor_policy"]
        assert policy["applied"] is True and policy["floor_types"] == ["cross_crystal"] and policy["combination"] == "single_floor"
        assert {r["noise_floor_source"] for r in document["per_residue"]} == {"cross_crystal"}
        assert all(r["noise_floor_same_crystal_A"] is None and r["noise_floor_cross_crystal_A"] is not None
                   for r in document["per_residue"])
    global_doc = _run(query, against, reference_pairs=[pair], floor_mode="global")
    assert global_doc["interpretation_threshold_A"] == global_doc["reference_floor"]["p99_A"]
    assert global_doc["input_sha256"]["reference_pair_1_1"] == sha(pair[0][0])
    assert global_doc["input_sha256"]["reference_pair_1_2"] == sha(pair[1][0])


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def test_several_reference_pairs_are_pooled_and_never_compared_across_pairs(tmp_path):
    query, against = _phys_pair(tmp_path)
    pairs = [((_jittered(tmp_path, f"p{k}a", jitter=0.1, seed=10 + k), "A"), (_jittered(tmp_path, f"p{k}b", jitter=0.1, seed=20 + k), "A"))
             for k in range(3)]
    document = _run(query, against, reference_pairs=pairs)
    floor = document["reference_floor"]
    assert len(floor["pairs"]) == 3  # one comparison per pair, not C(6,2)=15
    assert floor["n"] == 3 * 40
    assert floor["source_pairs"] == [["p0a.pdb:A", "p0b.pdb:A"], ["p1a.pdb:A", "p1b.pdb:A"], ["p2a.pdb:A", "p2b.pdb:A"]]
    assert {f"reference_pair_{k}_{m}" for k in (1, 2, 3) for m in (1, 2)} <= set(document["input_sha256"])


def test_both_floors_take_the_larger_value_and_name_the_floor_type(tmp_path):
    query, against = _phys_pair(tmp_path)
    # Same-crystal copies: quiet everywhere except positions 5-7 where they disagree by 1 A (modest enough
    # that the same-crystal floor RMSD stays below the cross-crystal one, so both floors set thresholds).
    quiet1 = _jittered(tmp_path, "c1", jitter=0.02, seed=31)
    quiet2 = tmp_path / "c2.pdb"
    shifted = helix_coords(40, jitter=0.02, seed=32)
    for index in (4, 5, 6):
        shifted[index][1] += 1.0
    write_pdb(quiet2, REFERENCE[:40], [tuple(c) for c in shifted], start_auth=1)
    same = [(quiet1, "A"), (quiet2, "A")]
    # Cross-crystal pair: moderately noisy everywhere (0.2 A per axis).
    pair = ((_jittered(tmp_path, "x1", jitter=0.2, seed=41), "A"), (_jittered(tmp_path, "x2", jitter=0.2, seed=42), "A"))
    for mode in ("global", "per-position"):
        both = _run(query, against, noise_copies=same, reference_pairs=[pair], floor_mode=mode)
        only_same = _run(query, against, noise_copies=same, floor_mode=mode)
        only_cross = _run(query, against, reference_pairs=[pair], floor_mode=mode)
        policy = both["floor_policy"]
        assert policy["floor_types"] == ["same_crystal", "cross_crystal"] and policy["combination"] == "larger_of_floors"
        s_p99, x_p99 = both["noise_floor"]["p99_A"], both["reference_floor"]["p99_A"]
        assert policy["global_p99_A"] == max(s_p99, x_p99)
        assert policy["global_p99_source"] == ("same_crystal" if s_p99 > x_p99 else "cross_crystal")
        s_rmsd, x_rmsd = both["noise_floor"]["rmsd_A"], both["reference_floor"]["rmsd_A"]
        rows = {r["uniprot_position"]: r for r in both["per_residue"]}
        if mode == "global":
            assert both["interpretation_threshold_A"] == max(s_p99, x_p99)
            assert all(r["noise_floor_threshold_A"] == max(s_p99, x_p99) for r in rows.values())
        else:
            assert policy["lower_bound_A"] == max(s_rmsd, x_rmsd)
            sources_seen = set()
            for r in rows.values():
                candidates = [v for v in (r["noise_floor_same_crystal_A"], r["noise_floor_cross_crystal_A"]) if v is not None]
                assert r["noise_floor_position_A"] == max(candidates)
                assert r["noise_floor_threshold_A"] == max(max(candidates), s_rmsd, x_rmsd)
                sources_seen.add(r["noise_floor_source"])
            assert sources_seen == {"same_crystal", "cross_crystal"}  # the floppy loop is same-crystal; the rest cross
            assert rows[6]["noise_floor_source"] == "same_crystal" and rows[25]["noise_floor_source"] == "cross_crystal"
        # Never less strict than either floor alone.
        for position, r in rows.items():
            other_same = {x["uniprot_position"]: x for x in only_same["per_residue"]}[position]
            other_cross = {x["uniprot_position"]: x for x in only_cross["per_residue"]}[position]
            assert r["noise_floor_threshold_A"] >= other_same["noise_floor_threshold_A"]
            assert r["noise_floor_threshold_A"] >= other_cross["noise_floor_threshold_A"]


def test_cross_crystal_floor_absorbs_variance_a_same_crystal_floor_calls_signal(tmp_path):
    # Query and against differ by ~0.1 A/axis of crystal-to-crystal noise. Same-crystal copies are far
    # tighter (0.01 A/axis), so a same-crystal floor flags most positions; an independent-crystal pair
    # with the same 0.1 A/axis noise does not.
    rng = np.random.default_rng(99)
    def noise(q):
        for c in q:
            for axis in range(3):
                c[axis] += rng.normal(0, 0.1)
    query, against = _phys_pair(tmp_path, query_edit=noise)
    tight = [(_jittered(tmp_path, "t1", jitter=0.01, seed=51), "A"), (_jittered(tmp_path, "t2", jitter=0.01, seed=52), "A")]
    pair = ((_jittered(tmp_path, "i1", jitter=0.1, seed=53), "A"), (_jittered(tmp_path, "i2", jitter=0.1, seed=54), "A"))
    same_only = _run(query, against, noise_copies=tight, floor_mode="per-position")
    with_cross = _run(query, against, noise_copies=tight, reference_pairs=[pair], floor_mode="per-position")
    flagged = lambda doc: sum(1 for r in doc["per_residue"] if r["above_noise_floor"])
    assert flagged(same_only) > 0.5 * 40
    assert flagged(with_cross) < 0.5 * flagged(same_only)


def test_default_behaviour_without_a_reference_pair_is_unchanged(tmp_path):
    query, against = _phys_pair(tmp_path)
    copies = [(_jittered(tmp_path, "d1", jitter=0.05, seed=61), "A"), (_jittered(tmp_path, "d2", jitter=0.05, seed=62), "A")]
    document = _run(query, against, noise_copies=copies)
    assert document["reference_floor"] is None
    assert document["floor_policy"]["floor_types"] == ["same_crystal"]
    assert document["floor_policy"]["combination"] == "single_floor"
    assert document["floor_policy"]["rule"] == "global p99 of the pooled copy-to-copy deviation, applied to every residue"
    assert document["noise_floor"]["floor_type"] == "same_crystal"
    assert {r["noise_floor_source"] for r in document["per_residue"]} == {"same_crystal"}
    assert not any(key.startswith("reference_pair") for key in document["input_sha256"])


def test_reference_pair_validation(tmp_path):
    query, against = _phys_pair(tmp_path)
    a = _jittered(tmp_path, "v1", jitter=0.1, seed=71)
    copy_of_a = tmp_path / "v1_copy.pdb"; copy_of_a.write_bytes(a.read_bytes())
    other_chain = tmp_path / "v3.pdb"
    write_pdb(other_chain, REFERENCE[:40], [tuple(c) for c in helix_coords(40, jitter=0.1, seed=72)], chain="B", start_auth=1)
    with pytest.raises(InputError, match="two different structure files"):
        _run(query, against, reference_pairs=[((a, "A"), (a, "A"))])
    with pytest.raises(InputError, match="two different structure files"):
        _run(query, against, reference_pairs=[((a, "A"), (copy_of_a, "A"))])  # identical content
    with pytest.raises(InputError, match="exactly two"):
        _run(query, against, reference_pairs=[((a, "A"),)])
    with pytest.raises(InputError, match="chain Z not found"):
        _run(query, against, reference_pairs=[((a, "A"), (other_chain, "Z"))])
    with pytest.raises(InputError, match="two noise copies or a reference pair"):
        _run(query, against, floor_mode="per-position")
    # Per-position mode is satisfied by a reference pair alone, and different chain ids are fine.
    ok = _run(query, against, reference_pairs=[((a, "A"), (other_chain, "B"))], floor_mode="per-position")
    assert ok["floor_policy"]["floor_types"] == ["cross_crystal"]


def test_reference_floor_and_terminus_filter_are_recorded_in_all_outputs(tmp_path):
    query, against = _phys_pair(tmp_path)
    pair = ((_jittered(tmp_path, "o1", jitter=0.1, seed=81), "A"), (_jittered(tmp_path, "o2", jitter=0.1, seed=82), "A"))
    copies = [(_jittered(tmp_path, "o3", jitter=0.05, seed=83), "A"), (_jittered(tmp_path, "o4", jitter=0.05, seed=84), "A")]
    document = _run(query, against, terminus_window=2, noise_copies=copies, reference_pairs=[pair], floor_mode="per-position")
    out = tmp_path / "out-cc"
    write_per_residue_outputs(out, document)
    header = (out / "PER_RESIDUE_DEVIATION.tsv").read_text().splitlines()[0].split("\t")
    assert header[-4:] == ["noise_floor_source", "noise_floor_same_crystal_A", "noise_floor_cross_crystal_A", "interpretability_reason"]
    run = json.loads((out / "RUN_MANIFEST.json").read_text())
    parameters = run["parameters"]
    assert parameters["floor_policy"]["floor_types"] == ["same_crystal", "cross_crystal"]
    assert parameters["reference_floor_pairs"] == [["o1.pdb:A", "o2.pdb:A"]]
    assert [i["sha256"] for i in parameters["reference_floor_inputs"]] == [sha(pair[0][0]), sha(pair[1][0])]
    assert parameters["terminus_filter"]["window_residues"] == 2
    assert run["input_sha256"]["reference_pair_1_1"] == sha(pair[0][0])
    assert any("independent crystals" in text for text in run["limitations"])
    assert any("chain terminus or chain break" in text for text in run["limitations"])


def test_cli_reference_pair_and_terminus_window(tmp_path):
    query, against = _phys_pair(tmp_path)
    manifest = tmp_path / "m.json"; manifest.write_text(json.dumps(manifest_for(query)), encoding="utf-8")
    reference = tmp_path / "ref.fasta"; reference.write_text(">r\n" + REFERENCE + "\n", encoding="utf-8")
    r1 = _jittered(tmp_path, "k1", jitter=0.1, seed=91); r2 = _jittered(tmp_path, "k2", jitter=0.1, seed=92, chain="B")
    base = ["per-residue", "--manifest", str(manifest), "--reference-sequence", str(reference), "--structure", str(query),
            "--chain", "A", "--against", str(against), "--against-chain", "A"]
    out = tmp_path / "cli-cc"
    # A bare PATH takes --against-chain (A); PATH:CHAIN names its own.
    assert cli_main(base + ["--reference-pair", str(r1), f"{r2}:B", "--floor-mode", "per-position",
                            "--terminus-window", "3", "--out", str(out)]) == 0
    document = json.loads((out / "PER_RESIDUE_DEVIATION.json").read_text())
    assert document["reference_floor"]["source_pairs"] == [["k1.pdb:A", "k2.pdb:B"]]
    assert document["terminus_filter"]["window_residues"] == 3
    off = tmp_path / "cli-off"
    assert cli_main(base + ["--terminus-window", "0", "--out", str(off)]) == 0
    assert json.loads((off / "PER_RESIDUE_DEVIATION.json").read_text())["terminus_filter"]["enabled"] is False
    assert cli_main(base + ["--terminus-window", "-1", "--out", str(tmp_path / "cli-bad")]) == 2
    assert cli_main(base + ["--reference-pair", str(r1), str(r1), "--out", str(tmp_path / "cli-same")]) == 2
