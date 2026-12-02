import json, tempfile, unittest
from pathlib import Path
from sf_csa.core import (
    DEFAULT_MECHANISM_FAMILIES,
    classify_hit,
    classify_title,
    sequence_sha,
    structural_category,
    verify_release,
)

class CoreTests(unittest.TestCase):
    def test_whole_architecture_requires_both_coverages(self):
        h={"alntmscore":"0.8","qcov":"0.9","tcov":"0.6"}
        self.assertEqual(structural_category(h,0.7,0.5),"domain_or_partial_match")

    def test_title_does_not_promote_function(self):
        q={"accession":"Q","mechanism_group":"tonb_heme_receptor"}
        h={"target":"X","theader":"toluene transporter outer membrane barrel"}
        label,*_=classify_hit(q,h,"whole_architecture_match")
        self.assertNotIn(label,{"exact_function_supported","probable_same_function"})

    def test_msp_stays_unresolved(self):
        q={"accession":"M","mechanism_group":"msp_contested"}
        h={"target":"X","theader":"major surface protein Msp"}
        label,*_=classify_hit(q,h,"whole_architecture_match")
        self.assertEqual(label,"unresolved_or_conflicted")


class MechanismFamilyTests(unittest.TestCase):
    """The family table moved from literals in classify_title into the manifest."""

    def test_refine_narrows_a_matched_family(self):
        # A TonB-dependent transporter is an importer; a heme one is a heme receptor.
        self.assertEqual(classify_title("TonB-dependent receptor"), "susc_raga_importer")
        self.assertEqual(classify_title("TonB-dependent hemoglobin receptor"), "tonb_heme_receptor")

    def test_defaults_and_explicit_families_agree(self):
        for title in ("BamA outer membrane protein assembly factor", "PorG type IX secretion",
                      "major surface protein Msp", "trimeric porin", "toluene transporter"):
            self.assertEqual(
                classify_title(title), classify_title(title, DEFAULT_MECHANISM_FAMILIES), title
            )

    def test_a_campaign_can_replace_the_table(self):
        families = [{"group": "flagellin", "pattern": r"flagell"}]
        self.assertEqual(classify_title("flagellin FliC", families), "flagellin")
        # And the periodontal families no longer apply.
        self.assertEqual(classify_title("BamA omp85", families), "unknown")


class VerifyReleaseTests(unittest.TestCase):
    """Expectations come from the database manifest, never from the release itself."""

    def _release(self, root: Path, query_count: int) -> Path:
        output = root / "release"
        (output / "targets").mkdir(parents=True)
        (output / "SF_CSA_RELEASE_MANIFEST.json").write_text(json.dumps({
            "query_count": query_count, "proteome_count": 63,
            "target_statuses": {"WP_014224802.1": "CONDITIONAL"}, "queries": [],
        }))
        return output

    def _databases(self, root: Path, expected_queries: int) -> Path:
        path = root / "database_manifest.json"
        path.write_text(json.dumps({"release_expectations": {
            "query_count": expected_queries, "proteome_count": 63,
            "target_statuses": {"WP_014224802.1": "CONDITIONAL"},
        }}))
        return path

    def test_a_release_matching_its_config_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.assertEqual(verify_release(self._release(root, 8), self._databases(root, 8)), [])

    def test_a_release_of_the_wrong_size_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            errors = verify_release(self._release(root, 7), self._databases(root, 8))
            self.assertTrue(any("expected 8 targets" in e for e in errors), errors)

    def test_without_a_config_the_shape_is_reported_unverified(self):
        """A release must not be allowed to supply its own expected shape."""
        with tempfile.TemporaryDirectory() as tmp:
            errors = verify_release(self._release(Path(tmp), 8))
            self.assertTrue(any("was not verified" in e for e in errors), errors)


# --- what `run` accepts, and what it records about the query --------------------
#
# Inputs are synthetic and built at test time; Foldseek and DIAMOND are stood in
# by the `stand_in_tools` fixture, so these check the pipeline's own decisions.

import pytest

from sf_csa import core
from sf_csa.cli import EXIT_BLOCKED, main
from conftest import OTHER_SEQUENCE, SEQUENCE, hetatm, write_run_inputs


def _assembly(release: Path) -> dict:
    return json.loads((release / "targets" / "EX0001" / "assembly_and_state.json").read_text())


@pytest.mark.parametrize("table", ["mechanism_families", "contested_groups", "divergence_sets"])
def test_run_refuses_a_database_manifest_that_omits_a_mechanism_table(tmp_path, stand_in_tools, table):
    """An omitted table is never filled in from built-in biology."""
    queries, databases = write_run_inputs(tmp_path / "c", drop_database=(table,))
    with pytest.raises(core.SFCSError, match=table):
        core.run_pipeline(queries, databases, tmp_path / "release")
    assert stand_in_tools["structure_searches"] == 0
    assert not (tmp_path / "release").exists(), "a refused run must not start a release"


def test_run_refuses_a_table_declared_as_null(tmp_path, stand_in_tools):
    queries, databases = write_run_inputs(tmp_path / "c", database={"divergence_sets": None})
    with pytest.raises(core.SFCSError, match="divergence_sets"):
        core.run_pipeline(queries, databases, tmp_path / "release")


def test_run_accepts_tables_declared_empty(tmp_path, stand_in_tools):
    """`[]` is a declaration ("nothing is contested"), not an omission."""
    queries, databases = write_run_inputs(
        tmp_path / "c",
        database={"mechanism_families": [], "contested_groups": [], "divergence_sets": []},
    )
    manifest = core.run_pipeline(queries, databases, tmp_path / "release")
    assert manifest["query_count"] == 1


def test_the_cli_reports_an_undeclared_table_as_fail_closed(tmp_path, stand_in_tools, capsys):
    queries, databases = write_run_inputs(tmp_path / "c", drop_database=("contested_groups",))
    code = main(["run", "--queries", str(queries), "--databases", str(databases),
                 "--output", str(tmp_path / "release")])
    err = capsys.readouterr().err
    assert code == EXIT_BLOCKED
    assert "fail-closed" in err and "contested_groups" in err


def test_query_state_records_a_declared_experimental_class(tmp_path, stand_in_tools):
    """The query is no longer written as a predicted monomer whatever it is."""
    queries, databases = write_run_inputs(
        tmp_path / "c", query={"structure_class": "exact_experimental_chain"}
    )
    core.run_pipeline(queries, databases, tmp_path / "release")
    assembly = _assembly(tmp_path / "release")
    assert assembly["structure_class"] == "exact_experimental_chain"
    assert assembly["query_state"] == "exact_experimental_chain"
    for key in ("ligand_state", "partners_and_stoichiometry"):
        assert "predicted_monomer" not in assembly[key], key
        assert assembly[key] == "not_resolved_by_sf_csa"


def test_a_predicted_monomer_class_keeps_its_recorded_wording(tmp_path, stand_in_tools):
    """Releases built from predicted monomers read exactly as before."""
    queries, databases = write_run_inputs(tmp_path / "c")
    core.run_pipeline(queries, databases, tmp_path / "release")
    assembly = _assembly(tmp_path / "release")
    assert assembly["structure_class"] == "exact_predicted_monomer_membrane_oriented"
    assert assembly["query_state"] == "predicted_monomer"
    assert assembly["ligand_state"] == "not_resolved_from_predicted_monomer"
    assert assembly["partners_and_stoichiometry"] == "not_resolved_from_predicted_monomer"


@pytest.mark.parametrize("value", [None, "", "   ", 7])
def test_a_query_without_a_structure_class_is_refused_before_any_search(tmp_path, stand_in_tools, value):
    if value is None:
        queries, databases = write_run_inputs(tmp_path / "c", drop_query=("structure_class",))
    else:
        queries, databases = write_run_inputs(tmp_path / "c", query={"structure_class": value})
    with pytest.raises(core.SFCSError, match="structure_class"):
        core.run_pipeline(queries, databases, tmp_path / "release")
    assert stand_in_tools["structure_searches"] == 0


@pytest.mark.parametrize("declare_chain", [True, False])
def test_a_two_chain_query_file_is_refused_before_any_search(tmp_path, stand_in_tools, declare_chain):
    """Chain A matches the FASTA, yet Foldseek would have searched chain B too."""
    queries, databases = write_run_inputs(
        tmp_path / "c",
        chains={"A": SEQUENCE, "B": OTHER_SEQUENCE},
        drop_query=() if declare_chain else ("chain",),
    )
    with pytest.raises(core.SFCSError, match=r"2 chains \(A, B\)"):
        core.run_pipeline(queries, databases, tmp_path / "release")
    assert stand_in_tools["structure_searches"] == 0


def test_a_file_holding_only_another_chain_is_refused_by_name(tmp_path, stand_in_tools):
    queries, databases = write_run_inputs(tmp_path / "c", chains={"B": SEQUENCE})
    with pytest.raises(core.SFCSError, match="holds chain B only, but chain A is declared"):
        core.run_pipeline(queries, databases, tmp_path / "release")


def test_waters_and_ions_in_other_chains_are_not_a_second_chain(tmp_path, stand_in_tools):
    extra = (hetatm(900, "HOH", "B", 1, "O"), hetatm(901, "ZN", "C", 1, "ZN"))
    queries, databases = write_run_inputs(tmp_path / "c", extra_lines=extra)
    assert core.run_pipeline(queries, databases, tmp_path / "release")["query_count"] == 1


def test_a_blank_chain_id_is_still_read_as_the_declared_chain(tmp_path, stand_in_tools):
    queries, databases = write_run_inputs(tmp_path / "c", chains={"": SEQUENCE})
    assert core.run_pipeline(queries, databases, tmp_path / "release")["query_count"] == 1


def test_pdb_chain_ids_counts_only_amino_acid_chains(tmp_path):
    from conftest import pdb_text

    path = tmp_path / "x.pdb"
    path.write_text(
        pdb_text({"A": "MKV", "B": "GS"}, (hetatm(9, "HOH", "W", 1, "O"),)), encoding="utf-8"
    )
    assert core.pdb_chain_ids(path) == ["A", "B"]


if __name__=="__main__": unittest.main()
