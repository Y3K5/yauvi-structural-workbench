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


def _run(query, against, **kwargs):
    return per_residue_deviation(
        manifest_for(query), REFERENCE,
        query_path=query, query_chain="A", against_path=against, against_chain="A", **kwargs)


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
    assert header[15:] == ["noise_floor_position_A", "noise_floor_threshold_A", "noise_floor_basis"]
    first_row = (out / "PER_RESIDUE_DEVIATION.tsv").read_text().splitlines()[1].split("\t")
    assert first_row[-1] in {"per_position", "global_p99_fallback"}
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
