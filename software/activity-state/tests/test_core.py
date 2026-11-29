"""The five signals, and the rules that turn them into a label."""
from __future__ import annotations

import json

import pytest

from actstate.cli import main
from actstate.core import LABELS, ProteinRecord, assess
from actstate.io import InputError, assessment_payload, read_annotation_table
from actstate.structure import read_structure
from conftest import TRIAD_ACT_SITE, sequence_with


# --- completeness --------------------------------------------------------


def test_intact_site_supports_completeness(intact_record):
    signal = assess(intact_record).signal("completeness")
    assert signal.state == "supported"
    assert "5H" in signal.detail and "9D" in signal.detail


def test_a_degraded_position_contradicts_completeness():
    record = ProteinRecord(
        accession="P", sequence=sequence_with(p5="A", p9="A"), act_site_raw=TRIAD_ACT_SITE
    )
    signal = assess(record).signal("completeness")
    assert signal.state == "contradicted"
    assert signal.values["degraded"] == {"5": "A", "9": "A"}


def test_no_annotation_leaves_completeness_unevaluated():
    signal = assess(ProteinRecord(accession="P", sequence="A" * 20)).signal("completeness")
    assert signal.state == "unevaluated"


def test_no_sequence_makes_completeness_unavailable():
    record = ProteinRecord(accession="P", act_site_raw=TRIAD_ACT_SITE)
    assert assess(record).signal("completeness").state == "unavailable"


def test_annotation_beyond_the_sequence_is_a_mismatch_not_a_disruption():
    """A short sequence and a long annotation are not the same entry."""
    record = ProteinRecord(accession="P", sequence="AAA", act_site_raw=TRIAD_ACT_SITE)
    signal = assess(record).signal("completeness")
    assert signal.state == "unavailable"
    assert signal.values["out_of_range"] == [5, 9, 14]


def test_experimental_evidence_is_counted(intact_record):
    assert assess(intact_record).signal("completeness").values["experimentally_evidenced"] == 2


# --- geometry ------------------------------------------------------------


def test_clustered_residues_support_geometry(intact_record, write_pdb, clustered_triad):
    structure = read_structure(write_pdb("x.pdb", clustered_triad))
    signal = assess(intact_record, structure=structure).signal("geometry")
    assert signal.state == "supported"
    assert signal.values["max_separation_angstrom"] < 16.0


def test_dispersed_residues_contradict_geometry(intact_record, write_pdb, dispersed_triad):
    structure = read_structure(write_pdb("x.pdb", dispersed_triad))
    signal = assess(intact_record, structure=structure).signal("geometry")
    assert signal.state == "contradicted"
    assert signal.values["max_separation_angstrom"] > 16.0


def test_no_structure_makes_geometry_unavailable(intact_record):
    assert assess(intact_record).signal("geometry").state == "unavailable"


def test_a_single_catalytic_position_has_no_geometry(write_pdb):
    record = ProteinRecord(accession="P", sequence=sequence_with(), act_site_raw="ACT_SITE 5")
    structure = read_structure(write_pdb("x.pdb", [(5, "HIS", (0.0, 0.0, 0.0))]))
    assert assess(record, structure=structure).signal("geometry").state == "unevaluated"


def test_unresolved_positions_block_geometry_rather_than_biasing_it(
    intact_record, write_pdb
):
    """Two of three residues missing from the coordinates is not a verdict.

    The state is `unevaluable` rather than `unavailable` since 2026-09-11: both mean
    "not judged", but they mean it for different reasons, and only this one says the
    declared set was incomplete. `unavailable` still means no structure was supplied.
    """
    structure = read_structure(write_pdb("x.pdb", [(5, "HIS", (0.0, 0.0, 0.0))]))
    signal = assess(intact_record, structure=structure).signal("geometry")
    assert signal.state == "unevaluable"
    assert signal.values["missing_from_structure"] == [9, 14]
    assert signal.values["declared_set_coverage"] == {"declared": 3, "resolved": 1}


def test_the_cluster_bound_is_configurable(intact_record, write_pdb, dispersed_triad):
    structure = read_structure(write_pdb("x.pdb", dispersed_triad))
    signal = assess(intact_record, structure=structure, max_separation=100.0).signal("geometry")
    assert signal.state == "supported"


# --- occupancy -----------------------------------------------------------


def test_declared_cofactor_absent_from_coordinates_is_apo(write_pdb, clustered_triad):
    record = ProteinRecord(
        accession="P",
        sequence=sequence_with(),
        act_site_raw=TRIAD_ACT_SITE,
        cofactor_raw="COFACTOR: Name=Zn(2+); Xref=ChEBI:CHEBI:29105;",
    )
    structure = read_structure(write_pdb("x.pdb", clustered_triad))
    assert assess(record, structure=structure).signal("occupancy").state == "contradicted"


def test_buffer_only_structure_is_still_apo(write_pdb, clustered_triad):
    record = ProteinRecord(
        accession="P",
        sequence=sequence_with(),
        act_site_raw=TRIAD_ACT_SITE,
        cofactor_raw="COFACTOR: Name=Zn(2+);",
    )
    structure = read_structure(
        write_pdb(
            "x.pdb", clustered_triad, heteroatoms=[("GOL", (9.0, 9.0, 9.0), "C")]
        )
    )
    assert assess(record, structure=structure).signal("occupancy").state == "contradicted"


def test_declared_and_present_cofactor_requires_identity_and_proximity(write_pdb, clustered_triad):
    record = ProteinRecord(
        accession="P",
        sequence=sequence_with(),
        act_site_raw=TRIAD_ACT_SITE,
        cofactor_raw="COFACTOR: Name=Zn(2+);",
    )
    structure = read_structure(
        write_pdb("x.pdb", clustered_triad, heteroatoms=[("ZN", (2.0, 1.5, 1.0), "ZN")])
    )
    assert assess(record, structure=structure).signal("occupancy").state == "unavailable"


def test_no_cofactor_declared_or_present_is_not_a_question(
    intact_record, write_pdb, clustered_triad
):
    structure = read_structure(write_pdb("x.pdb", clustered_triad))
    assert assess(intact_record, structure=structure).signal("occupancy").state == "unevaluated"


# --- conformation and assembly ------------------------------------------


def test_conformation_is_unavailable_without_a_comparison(intact_record):
    """The fail-closed case: no aligner run means no conclusion, not a neutral one."""
    signal = assess(intact_record).signal("conformation")
    assert signal.state == "unavailable"
    assert "aligner" in signal.detail


def test_an_active_reference_supports_conformation(intact_record):
    signal = assess(
        intact_record, reference_comparison={"reference": "1ABC", "state": "active", "score": 0.9}
    ).signal("conformation")
    assert signal.state == "supported"
    assert signal.values["reference"] == "1ABC"


def test_an_inactive_reference_contradicts_conformation(intact_record):
    signal = assess(
        intact_record, reference_comparison={"reference": "2XYZ", "state": "inactive"}
    ).signal("conformation")
    assert signal.state == "contradicted"


def test_an_uninterpretable_comparison_is_unavailable(intact_record):
    signal = assess(intact_record, reference_comparison={"score": 0.9}).signal("conformation")
    assert signal.state == "unavailable"


def test_assembly_reads_fold_state(intact_record):
    assert (
        assess(intact_record, fold_state={"state": "active_assembly"}).signal("assembly").state
        == "supported"
    )
    assert (
        assess(intact_record, fold_state={"state": "isolated_fold"}).signal("assembly").state
        == "contradicted"
    )
    assert assess(intact_record).signal("assembly").state == "unavailable"


# --- labelling rules -----------------------------------------------------


def test_no_annotation_is_indeterminate_never_inactive():
    """Rule 1. Absence of annotation is not evidence of absence of function."""
    result = assess(ProteinRecord(accession="P", sequence="A" * 20))
    assert result.label == "indeterminate"


def _degraded_triad(clustered_triad):
    """The clustered triad as a reference with Ala at 5 and 9 would deposit it."""
    return [(seq, "ALA" if seq in (5, 9) else name, xyz) for seq, name, xyz in clustered_triad]


def test_a_disrupted_site_is_decisive_even_with_good_geometry(write_pdb, clustered_triad):
    record = ProteinRecord(
        accession="P", sequence=sequence_with(p5="A", p9="A"), act_site_raw=TRIAD_ACT_SITE
    )
    structure = read_structure(write_pdb("x.pdb", _degraded_triad(clustered_triad)))
    # Rule 4: the disruption has to be established against an expected residue.
    # This test asserted the label from the residue set alone until 2026-09-02.
    result = assess(record, structure=structure, expected_residues={5: "H", 9: "D"})
    assert result.label == "active_site_disrupted"
    # Geometry still reports separately; it is not overwritten by the label.
    assert result.signal("geometry").state == "supported"


def test_without_an_expected_residue_the_same_site_caps_at_indeterminate(
    write_pdb, clustered_triad
):
    """The other half of rule 4, on exactly the input above."""
    record = ProteinRecord(
        accession="P", sequence=sequence_with(p5="A", p9="A"), act_site_raw=TRIAD_ACT_SITE
    )
    structure = read_structure(write_pdb("x.pdb", _degraded_triad(clustered_triad)))
    result = assess(record, structure=structure)
    assert result.label == "indeterminate"
    assert result.signal("completeness").state == "contradicted"
    assert result.signal("geometry").state == "supported"


def test_a_predicted_model_can_never_be_active_state_supported(
    intact_record, write_pdb, clustered_triad
):
    """Rule 2."""
    structure = read_structure(
        write_pdb(
            "AF-P-F1.pdb", clustered_triad, header="HEADER    PREDICTED\nREMARK ALPHAFOLD\n"
        )
    )
    result = assess(
        intact_record,
        structure=structure,
        reference_comparison={"reference": "1ABC", "state": "active"},
        fold_state={"state": "active_assembly"},
    )
    assert result.label == "probable_active"
    assert "predicted model" in result.rationale


def test_unverified_cofactor_prevents_full_support_on_experimental_coordinates(write_pdb, clustered_triad):
    record = ProteinRecord(
        accession="P",
        sequence=sequence_with(),
        act_site_raw=TRIAD_ACT_SITE,
        cofactor_raw="COFACTOR: Name=Zn(2+);",
    )
    structure = read_structure(
        write_pdb(
            "e.pdb",
            clustered_triad,
            header="HEADER    HYDROLASE   01-JAN-26   0AAA\n",
            heteroatoms=[("ZN", (2.0, 1.5, 1.0), "ZN")],
        )
    )
    result = assess(
        record,
        structure=structure,
        reference_comparison={"reference": "1ABC", "state": "active"},
        fold_state={"state": "active_assembly"},
    )
    assert result.label == "probable_active"


def test_an_unavailable_signal_caps_the_label_at_probable(
    intact_record, write_pdb, clustered_triad
):
    """Rule 3: an unevaluated signal never quietly stops mattering."""
    structure = read_structure(
        write_pdb("e.pdb", clustered_triad, header="HEADER    HYDROLASE   01-JAN-26   0AAA\n")
    )
    result = assess(intact_record, structure=structure)
    assert result.label == "probable_active"
    assert "conformation" in result.rationale


def test_dispersed_geometry_is_an_inactive_conformation(
    intact_record, write_pdb, dispersed_triad
):
    structure = read_structure(write_pdb("d.pdb", dispersed_triad))
    assert assess(intact_record, structure=structure).label == "inactive_conformation"


def test_every_label_is_in_the_closed_vocabulary(intact_record):
    assert assess(intact_record).label in LABELS


def test_an_invented_label_is_rejected():
    from actstate.core import ActivityAssessment

    with pytest.raises(ValueError, match="closed vocabulary"):
        ActivityAssessment(accession="P", label="probably_fine", signals=())


def test_a_signal_must_explain_itself():
    from actstate.core import Signal

    with pytest.raises(ValueError, match="must explain itself"):
        Signal("completeness", "supported", "")


def test_an_unknown_signal_state_is_rejected():
    from actstate.core import Signal

    with pytest.raises(ValueError, match="unknown signal state"):
        Signal("completeness", "probably", "detail")


def test_every_assessment_reports_all_five_signals(intact_record):
    names = [s.name for s in assess(intact_record).signals]
    assert names == ["completeness", "geometry", "occupancy", "conformation", "assembly"]


def test_unparsed_features_are_surfaced_on_the_assessment():
    record = ProteinRecord(
        accession="P", sequence=sequence_with(), act_site_raw="ACT_SITE ?; ACT_SITE 5"
    )
    assert assess(record).unparsed_features == ("ACT_SITE ?",)


# --- a declared ion that is also a buffer ion -----------------------------


def _record(cofactor="", **kwargs):
    return ProteinRecord(
        accession="P",
        sequence=kwargs.pop("sequence", sequence_with()),
        act_site_raw=kwargs.pop("act_site_raw", TRIAD_ACT_SITE),
        cofactor_raw="".join(f"COFACTOR: Name={name}; " for name in cofactor.split("|") if name),
        **kwargs,
    )


def _ion(code, seq=901):
    return {"res": code, "seq": seq, "xyz": (2.0, 1.5, 1.0), "record": "HETATM",
            "atoms": (code,)}


@pytest.mark.parametrize(
    ("declared", "code"), [("Na(+)", "NA"), ("K(+)", "K"), ("chloride", "CL")]
)
def test_a_declared_buffer_ion_that_is_present_is_not_called_apo(
    write_atoms, triad_entries, declared, code
):
    structure = read_structure(write_atoms("i.pdb", triad_entries + [_ion(code)]))
    result = assess(_record(declared), structure=structure)
    signal = result.signal("occupancy")
    assert signal.state == "unavailable"
    assert signal.detail.startswith("declared ion present, occupancy not assessed")
    assert signal.values["declared_ions_present"] == [code]
    assert result.label == "probable_active"


def test_a_declared_ion_that_is_absent_is_still_apo(write_atoms, triad_entries):
    # Sodium in the file is not the declared potassium.
    structure = read_structure(write_atoms("i.pdb", triad_entries + [_ion("NA")]))
    result = assess(_record("K(+)"), structure=structure)
    assert result.signal("occupancy").state == "contradicted"
    assert result.label == "apo_but_competent"


def test_an_undeclared_buffer_ion_still_does_not_count(write_atoms, triad_entries):
    structure = read_structure(write_atoms("i.pdb", triad_entries + [_ion("NA")]))
    assert assess(_record("Zn(2+)"), structure=structure).signal("occupancy").state == "contradicted"


def test_a_second_declared_cofactor_that_is_missing_is_named(write_atoms, triad_entries):
    structure = read_structure(write_atoms("i.pdb", triad_entries + [_ion("K")]))
    signal = assess(_record("K(+)|Zn(2+)"), structure=structure).signal("occupancy")
    assert signal.state == "unavailable"
    assert signal.values["declared_not_found"] == ["Zn(2+)"]
    assert "Zn(2+)" in signal.detail


def test_a_phospho_residue_does_not_become_a_phantom_cofactor(write_atoms, triad_entries):
    entries = triad_entries[:2] + [
        {"res": "SEP", "seq": 14, "xyz": (2.0, 3.5, 0.0), "record": "HETATM"}
    ]
    structure = read_structure(write_atoms("p.pdb", entries))
    result = assess(_record("Zn(2+)"), structure=structure)
    assert result.signal("geometry").state == "supported"
    # Before: SEP counted as a cofactor group, so the missing zinc went unreported.
    assert result.signal("occupancy").state == "contradicted"


# --- numbering and identity are checked, not assumed -----------------------

SUPPORT = {
    "reference_comparison": {"reference": "0REF", "state": "active"},
    "fold_state": {"state": "active_assembly"},
}


def test_a_structure_numbered_differently_is_unevaluable(write_atoms):
    # Right positions, wrong residues: a mature- or construct-numbered file.
    structure = read_structure(write_atoms("n.pdb", [
        {"res": "ALA", "seq": 5, "xyz": (0.0, 0.0, 0.0)},
        {"res": "LEU", "seq": 9, "xyz": (4.0, 0.0, 0.0)},
        {"res": "GLY", "seq": 14, "xyz": (2.0, 3.5, 0.0)},
    ]))
    result = assess(_record(), structure=structure, **SUPPORT)
    signal = result.signal("geometry")
    assert signal.state == "unevaluable"
    assert signal.detail.startswith("numbering or identity mismatch")
    assert signal.values["identity_mismatch"] == {
        "5": {"reference": "H", "coordinates": "ALA"},
        "9": {"reference": "D", "coordinates": "LEU"},
        "14": {"reference": "S", "coordinates": "GLY"},
    }
    assert "max_separation_angstrom" not in signal.values
    assert result.label == "indeterminate"
    assert result.rationale == signal.detail


def test_one_mismatched_position_is_enough(write_atoms, triad_entries):
    entries = triad_entries[:2] + [{"res": "ALA", "seq": 14, "xyz": (2.0, 3.5, 0.0)}]
    structure = read_structure(write_atoms("m.pdb", entries))
    result = assess(_record(), structure=structure)
    assert result.signal("geometry").state == "unevaluable"
    assert list(result.signal("geometry").values["identity_mismatch"]) == ["14"]
    assert result.label == "indeterminate"


@pytest.mark.parametrize(
    "entry",
    [
        {"res": "LEU", "seq": 5, "xyz": (0.0, 0.0, 0.0)},   # wrong residue
        {"res": "HIS", "seq": 6, "xyz": (0.0, 0.0, 0.0)},   # nothing at position 5
    ],
)
def test_a_single_declared_position_is_checked_too(write_atoms, entry):
    structure = read_structure(write_atoms("s.pdb", [entry]))
    result = assess(_record(act_site_raw="ACT_SITE 5"), structure=structure, **SUPPORT)
    assert result.signal("geometry").state == "unevaluable"
    assert result.label == "indeterminate"


def test_a_protonation_state_name_is_not_a_mismatch(write_atoms, triad_entries):
    entries = [dict(triad_entries[0], res="HIE"), *triad_entries[1:]]
    structure = read_structure(write_atoms("h.pdb", entries))
    assert assess(_record(), structure=structure).signal("geometry").state == "supported"


def test_one_matching_chain_is_enough_for_a_single_position(write_atoms):
    structure = read_structure(write_atoms("c.pdb", [
        {"res": "HIS", "seq": 5, "xyz": (0.0, 0.0, 0.0), "chain": "A"},
        {"res": "LEU", "seq": 5, "xyz": (9.0, 0.0, 0.0), "chain": "B"},
    ]))
    result = assess(_record(act_site_raw="ACT_SITE 5"), structure=structure)
    assert result.signal("geometry").state == "unevaluated"


def test_a_position_present_only_with_an_insertion_code_is_unevaluable(
    write_atoms, triad_entries
):
    entries = triad_entries[:2] + [
        {"res": "SER", "seq": 14, "ins": "A", "xyz": (2.0, 3.5, 0.0)}
    ]
    structure = read_structure(write_atoms("ins.pdb", entries))
    result = assess(_record(), structure=structure)
    signal = result.signal("geometry")
    assert signal.state == "unevaluable"
    assert signal.values["insertion_coded_only"] == {"14": ["A"]}
    assert "insertion code" in signal.detail
    assert result.label == "indeterminate"


# --- declared coordinate provenance ----------------------------------------


def _triad_structure(write_atoms, triad_entries, header="HEADER    HYDROLASE\n"):
    return read_structure(write_atoms("t.pdb", triad_entries, header=header))


def test_a_declared_prediction_is_capped_without_any_header_hint(write_atoms, triad_entries):
    structure = _triad_structure(write_atoms, triad_entries)
    result = assess(
        _record(coordinate_provenance="predicted"), structure=structure, **SUPPORT
    )
    assert result.label == "probable_active"
    assert "declared predicted" in result.rationale
    assert result.coordinate_provenance["declared"] == "predicted"


def test_a_declaration_of_experimental_wins_over_a_header_hint_and_says_so(
    write_atoms, triad_entries
):
    structure = _triad_structure(
        write_atoms, triad_entries, header="REMARK   STARTING MODEL: ALPHAFOLD\n"
    )
    assert structure.is_predicted
    result = assess(
        _record(coordinate_provenance="experimental"), structure=structure, **SUPPORT
    )
    assert result.label == "active_state_supported"
    assert result.coordinate_provenance["detected_hint"] == "header names AlphaFold"
    assert "declared experimental" in result.rationale
    assert "header names AlphaFold" in result.rationale


def test_a_blank_declaration_is_reported_as_none_given(write_atoms, triad_entries):
    structure = _triad_structure(write_atoms, triad_entries)
    result = assess(_record(coordinate_provenance=""), structure=structure)
    assert result.coordinate_provenance["declared"] is None
    assert "no coordinate provenance was declared" in result.coordinate_provenance["note"]


def test_the_strongest_label_says_when_no_provenance_was_declared(write_atoms, triad_entries):
    structure = _triad_structure(write_atoms, triad_entries)
    result = assess(_record(), structure=structure, **SUPPORT)
    assert result.label == "active_state_supported"
    assert "no coordinate provenance was declared" in result.rationale
    assert result.coordinate_provenance["declared"] is None


def test_without_a_declaration_other_results_carry_no_new_field(write_atoms, triad_entries):
    structure = _triad_structure(write_atoms, triad_entries)
    result = assess(_record(), structure=structure)
    assert result.label == "probable_active"
    assert result.coordinate_provenance is None
    assert "coordinate_provenance" not in assessment_payload(result)


def test_provenance_is_read_from_the_annotation_table(tmp_path, write_atoms, triad_entries):
    structures = tmp_path / "structures"
    structures.mkdir()
    write_atoms("structures/P.pdb", triad_entries)
    (tmp_path / "annotations.tsv").write_text(
        "Entry\tSequence\tft_act_site\tcoordinate_provenance\n"
        f"P\t{sequence_with()}\tACT_SITE 5; ACT_SITE 9; ACT_SITE 14\tPredicted\n",
        encoding="utf-8",
    )
    out = tmp_path / "out"
    assert main(["run", "--in", str(tmp_path), "--out", str(out)]) == 0
    entry = json.loads((out / "ACTIVITY_STATE.json").read_text())["assessments"][0]
    assert entry["coordinate_provenance"]["declared"] == "predicted"
    assert "declared predicted" in entry["rationale"]


def test_an_unknown_provenance_word_is_refused(tmp_path):
    path = tmp_path / "annotations.tsv"
    path.write_text("Entry\tcoordinate_provenance\nP\tx-ray\n", encoding="utf-8")
    with pytest.raises(InputError, match="experimental"):
        read_annotation_table(path)
