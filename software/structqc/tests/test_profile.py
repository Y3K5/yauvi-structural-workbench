"""Tests for `structqc profile` (STRUCTURE_PROFILE.json, schema 1.0).

Every structure here is synthetic and built at test time; nothing is downloaded.
Detection is software-tested on these fixtures only. Software checks do not prove biology.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path
import re

import pytest

from structqc.cli import main
from structqc.core import InputError, analyze
from structqc.profile import PROFILE_FILE, profile_structure

SCHEMA_PATH = Path(__file__).resolve().parents[1] / "schemas" / "structure_profile.schema.json"
SCHEMA = json.loads(SCHEMA_PATH.read_text(encoding="utf-8"))
THREE = {"A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE", "G": "GLY", "H": "HIS", "I": "ILE",
         "K": "LYS", "L": "LEU", "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG", "S": "SER",
         "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR"}
BACKBONE = (("N", 0.0, 0.0, "N"), ("CA", 1.46, 0.0, "C"), ("C", 2.4, 0.9, "C"), ("O", 2.4, 2.1, "O"))
SEQUENCE = "MKTAYI"
DECLARED_ONLY = ("membrane_class", "protein_family", "reference_numbering_scheme", "signal_peptide_length")


# --- synthetic structure writers ---------------------------------------------------------

class Pdb:
    def __init__(self, header=()):
        self.lines = list(header)
        self.serial = 1

    def atom(self, record, name, resname, chain, number, x, y, z, element, icode="", b=50.0):
        field = f" {name:<3s}" if len(name) < 4 and len(element) == 1 else f"{name:<4s}"
        self.lines.append(f"{record:<6s}{self.serial:5d} {field} {resname:>3s} {chain}{number:4d}{icode:1s}   "
                          f"{x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{b:6.2f}          {element:>2s}")
        self.serial += 1

    def peptide(self, chain, residues, z=0.0, numbers=None, hetatm=(), b_factors=None, x0=0.0):
        """A straight backbone; each C sits 1.66 A from the next residue's N."""
        names = [THREE[r] if len(r) == 1 else r for r in residues]
        numbers = numbers or [(i + 1, "") for i in range(len(names))]
        for i, (resname, (number, icode)) in enumerate(zip(names, numbers)):
            record = "HETATM" if resname in hetatm else "ATOM"
            b = b_factors[i] if b_factors else 50.0
            for name, dx, dy, element in BACKBONE:
                self.atom(record, name, resname, chain, number, x0 + 3.8 * i + dx, dy, z, element, icode, b)
        self.lines.append("TER")

    def nucleotides(self, chain, names, z):
        """Each O3' sits 1.6 A from the next residue's P."""
        for i, resname in enumerate(names):
            for name, dx, element in (("P", 0.0, "P"), ("C1'", 2.0, "C"), ("O3'", 4.4, "O")):
                self.atom("ATOM", name, resname, chain, i + 1, 6.0 * i + dx, 5.0, z, element)
        self.lines.append("TER")

    def write(self, path):
        path.write_text("\n".join(self.lines + ["END"]) + "\n", encoding="utf-8")
        return path


def cif(path, chains, header=()):
    """A minimal mmCIF: chains is a list of (chain_id, sequence)."""
    rows, serial = [], 1
    for entity, (chain_id, sequence) in enumerate(chains, start=1):
        for i, letter in enumerate(sequence):
            for name, dx, dy, element in BACKBONE:
                rows.append(f"ATOM {serial} {element} {name} . {THREE[letter]} {chain_id} {entity} {i + 1} ? "
                            f"{3.8 * i + dx:.3f} {dy:.3f} {20.0 * entity:.3f} 1.00 50.00 {i + 1} {THREE[letter]} "
                            f"{chain_id} {name} 1")
                serial += 1
    columns = ["group_PDB", "id", "type_symbol", "label_atom_id", "label_alt_id", "label_comp_id",
               "label_asym_id", "label_entity_id", "label_seq_id", "pdbx_PDB_ins_code", "Cartn_x", "Cartn_y",
               "Cartn_z", "occupancy", "B_iso_or_equiv", "auth_seq_id", "auth_comp_id", "auth_asym_id",
               "auth_atom_id", "pdbx_PDB_model_num"]
    text = ["data_synthetic", "#", *header, "#", "loop_", *[f"_atom_site.{c}" for c in columns], *rows, "#"]
    path.write_text("\n".join(text) + "\n", encoding="utf-8")
    return path


# --- fixtures: each returns (structure path, profile keyword arguments) --------------------

def single_chain(d):
    p = Pdb(["EXPDTA    X-RAY DIFFRACTION"])
    p.peptide("A", SEQUENCE)
    return p.write(d / "single_chain.pdb"), {}


def homo_dimer(d):
    p = Pdb()
    p.peptide("A", SEQUENCE)
    p.peptide("B", SEQUENCE, z=20.0)
    return p.write(d / "homo_dimer.pdb"), {}


def hetero_dimer(d):
    p = Pdb()
    p.peptide("A", SEQUENCE)
    p.peptide("B", "GSLVEF", z=20.0)
    return p.write(d / "hetero_dimer.pdb"), {}


def protein_dna(d):
    p = Pdb()
    p.peptide("A", SEQUENCE)
    p.nucleotides("B", ["DA", "DT", "DG", "DC"], z=15.0)
    return p.write(d / "protein_dna.pdb"), {}


def nmr_two_models(d):
    p = Pdb(["EXPDTA    SOLUTION NMR"])
    for model in (1, 2):
        p.lines.append(f"MODEL     {model:4d}")
        p.peptide("A", SEQUENCE, x0=0.1 * model)
        p.lines.append("ENDMDL")
    return p.write(d / "nmr_two_models.pdb"), {}


def insertion_codes(d):
    p = Pdb()
    p.peptide("H", "MKTAY", numbers=[(50, ""), (51, ""), (52, ""), (52, "A"), (53, "")])
    return p.write(d / "insertion_codes.pdb"), {}


def modified_residues(d):
    p = Pdb()
    p.peptide("A", ["ALA", "MSE", "GLY", "SEP", "LYS", "MLY", "TYR"], hetatm=("MSE", "SEP", "MLY"))
    return p.write(d / "modified_residues.pdb"), {}


def hetero_groups(d):
    p = Pdb()
    p.peptide("A", SEQUENCE)
    for i in range(3):
        p.atom("HETATM", "O", "HOH", "A", 101 + i, 2.0 * i, 10.0, 30.0, "O")
    p.atom("HETATM", "NA", "NA", "A", 201, 0.0, 15.0, 30.0, "NA")
    p.atom("HETATM", "ZN", "ZN", "A", 202, 3.0, 15.0, 30.0, "ZN")
    for i, (name, element) in enumerate((("C1", "C"), ("O1", "O"), ("C2", "C"), ("O2", "O"), ("C3", "C"), ("O3", "O"))):
        p.atom("HETATM", name, "GOL", "A", 301, 1.4 * i, 20.0, 30.0, element)
    return p.write(d / "hetero_groups.pdb"), {}


def predicted_plddt(d):
    p = Pdb(["REMARK   1 SYNTHETIC MODEL WRITTEN IN THE STYLE OF ALPHAFOLD OUTPUT"])
    p.peptide("A", SEQUENCE, b_factors=[92.1, 88.4, 75.0, 61.2, 48.9, 33.3])
    provenance = {"class": "predicted", "method": "AlphaFold", "confidence_encoding": "plddt_in_bfactor"}
    return p.write(d / "predicted_plddt.pdb"), {"provenance": provenance}


def numbering_gap(d):
    p = Pdb()
    p.peptide("A", "MKTAY", numbers=[(1, ""), (2, ""), (3, ""), (10, ""), (11, "")])
    # Move residues 10 and 11 away so the gap is also a geometric break.
    p.lines = [line if not line.startswith("ATOM") or int(line[22:26]) < 10 else
               line[:30] + f"{float(line[30:38]) + 20.0:8.3f}" + line[38:] for line in p.lines]
    return p.write(d / "numbering_gap.pdb"), {}


def mmcif_two_character_chains(d):
    return cif(d / "two_character_chains.cif", [("AA", SEQUENCE), ("AB", SEQUENCE)],
               header=["_exptl.entry_id SYNTH", "_exptl.method 'ELECTRON MICROSCOPY'"]), {}


def mmcif_modelcif(d):
    return cif(d / "modelcif.cif", [("A", SEQUENCE)],
               header=["_ma_qa_metric.id 1", "_ma_qa_metric.name pLDDT", "_ma_qa_metric.mode local"]), {}


FIXTURES = {f.__name__: f for f in (
    single_chain, homo_dimer, hetero_dimer, protein_dna, nmr_two_models, insertion_codes,
    modified_residues, hetero_groups, predicted_plddt, numbering_gap, mmcif_two_character_chains,
    mmcif_modelcif)}


def profiled(tmp_path, name, **extra):
    path, kwargs = FIXTURES[name](tmp_path)
    return profile_structure(path, **{**kwargs, **extra})


def facts(document):
    return {key: fact["value"] for key, fact in document["facts"].items()}


# --- a small JSON Schema checker for exactly the keywords the schema uses -------------------
# The full `jsonschema` package is not a declared dependency, so this keeps the schema test
# running everywhere. A test below fails if the schema starts using a keyword it ignores.

CHECKED = {"$ref", "oneOf", "const", "enum", "type", "required", "properties", "additionalProperties",
           "items", "minItems", "minimum", "maximum", "minLength", "maxLength", "pattern"}
ANNOTATIONS = {"$schema", "$id", "title", "description", "$defs"}
TYPES = {"object": lambda v: isinstance(v, dict), "array": lambda v: isinstance(v, list),
         "string": lambda v: isinstance(v, str), "boolean": lambda v: isinstance(v, bool),
         "null": lambda v: v is None,
         "integer": lambda v: isinstance(v, int) and not isinstance(v, bool),
         "number": lambda v: isinstance(v, (int, float)) and not isinstance(v, bool)}


def schema_errors(value, schema, at="$"):
    if "$ref" in schema:
        return schema_errors(value, SCHEMA["$defs"][schema["$ref"].rsplit("/", 1)[-1]], at)
    if "oneOf" in schema:
        matches = sum(not schema_errors(value, option, at) for option in schema["oneOf"])
        return [] if matches == 1 else [f"{at}: matches {matches} of oneOf"]
    errors = []
    if "const" in schema and value != schema["const"]:
        errors.append(f"{at}: {value!r} is not {schema['const']!r}")
    if "enum" in schema and value not in schema["enum"]:
        errors.append(f"{at}: {value!r} not in {schema['enum']}")
    if "type" in schema:
        allowed = schema["type"] if isinstance(schema["type"], list) else [schema["type"]]
        if not any(TYPES[t](value) for t in allowed):
            return errors + [f"{at}: {type(value).__name__} is not {allowed}"]
    if isinstance(value, dict):
        errors += [f"{at}: missing {key}" for key in schema.get("required", []) if key not in value]
        properties = schema.get("properties", {})
        if schema.get("additionalProperties") is False:
            errors += [f"{at}: unexpected {key}" for key in value if key not in properties]
        for key, child in value.items():
            if key in properties:
                errors += schema_errors(child, properties[key], f"{at}.{key}")
    if isinstance(value, list):
        if len(value) < schema.get("minItems", 0):
            errors.append(f"{at}: fewer than {schema['minItems']} items")
        for i, item in enumerate(value):
            if "items" in schema:
                errors += schema_errors(item, schema["items"], f"{at}[{i}]")
    if TYPES["number"](value):
        if "minimum" in schema and value < schema["minimum"]:
            errors.append(f"{at}: {value} < {schema['minimum']}")
        if "maximum" in schema and value > schema["maximum"]:
            errors.append(f"{at}: {value} > {schema['maximum']}")
    if isinstance(value, str):
        if len(value) < schema.get("minLength", 0) or len(value) > schema.get("maxLength", len(value)):
            errors.append(f"{at}: length {len(value)} outside the allowed range")
        if "pattern" in schema and not re.search(schema["pattern"], value):
            errors.append(f"{at}: {value!r} does not match {schema['pattern']}")
    return errors


def test_schema_uses_only_keywords_this_test_checks():
    def walk(node):
        if isinstance(node, dict):
            for key, child in node.items():
                if key in ("properties", "$defs"):
                    for sub in child.values():
                        yield from walk(sub)
                    continue
                yield key
                if key not in ("enum", "const", "required", "type", "pattern", "$ref"):
                    yield from walk(child)
        elif isinstance(node, list):
            for child in node:
                yield from walk(child)
    used = set(walk(SCHEMA))
    assert used <= CHECKED | ANNOTATIONS, sorted(used - CHECKED - ANNOTATIONS)


@pytest.mark.parametrize("name", sorted(FIXTURES))
def test_every_fixture_profile_matches_the_schema(tmp_path, name):
    document = profiled(tmp_path, name)
    assert schema_errors(document, SCHEMA) == []
    for fact in document["facts"].values():
        assert fact["source"] in ("detected", "declared", "unknown")
        assert fact["evidence"]
        if fact["source"] == "unknown":
            assert fact["value"] is None


def test_schema_refuses_a_value_whose_source_is_unknown(tmp_path):
    document = profiled(tmp_path, "single_chain")
    broken = copy.deepcopy(document)
    broken["facts"]["membrane_class"] = {"value": "none", "source": "unknown", "evidence": "x"}
    assert schema_errors(broken, SCHEMA)
    broken = copy.deepcopy(document)
    broken["facts"]["membrane_class"] = {"value": "none", "source": "detected", "evidence": "x"}
    assert schema_errors(broken, SCHEMA), "membrane class can only be declared"
    del broken["facts"]["membrane_class"]
    assert schema_errors(broken, SCHEMA)


def test_schema_and_profiles_pass_a_full_json_schema_validator(tmp_path):
    jsonschema = pytest.importorskip("jsonschema")
    jsonschema.Draft202012Validator.check_schema(SCHEMA)
    validator = jsonschema.Draft202012Validator(SCHEMA)
    for name in FIXTURES:
        folder = tmp_path / name
        folder.mkdir()
        assert list(validator.iter_errors(profiled(folder, name))) == []
    broken = profiled(tmp_path, "single_chain")
    broken["facts"]["protein_family"] = {"value": "ABL1", "source": "unknown", "evidence": "x"}
    assert list(validator.iter_errors(broken))


# --- what each fixture's profile says --------------------------------------------------------

def test_single_chain_profile_and_declared_fields_stay_unknown(tmp_path):
    document = profiled(tmp_path, "single_chain")
    value = facts(document)
    assert value["polymer_chains"] == [{"chain_id": "A", "polymer_type": "protein", "residues": 6,
                                        "amino_acid_residues": 6, "dna_residues": 0, "rna_residues": 0,
                                        "other_polymer_residues": 0}]
    assert value["model_count"] == 1 and value["atom_count"] == 24
    assert value["experimental_method"] == ["X-RAY DIFFRACTION"]
    assert value["longest_chain_id"] == {"characters": 1, "chain_id": "A"}
    assert value["chain_breaks"] == [{"chain_id": "A", "peptide_breaks": 0, "after": []}]
    assert value["unresolved_stretches"] == [{"chain_id": "A", "numbering_gaps": []}]
    assert value["insertion_codes"] == [] and value["modified_residues"] == []
    assert value["hetero_groups"] == {"water": [], "ions": [], "other_ligands": []}
    for key in (*DECLARED_ONLY, "declared_provenance", "reference_leading_residues"):
        assert document["facts"][key]["source"] == "unknown" and document["facts"][key]["value"] is None
    assert document["warnings"] == []
    assert document["coordinate"]["file_name"] == "single_chain.pdb"


def test_identical_sequence_groups_for_homo_and_hetero_dimers(tmp_path):
    homo = facts(profiled(tmp_path, "homo_dimer"))["identical_sequence_groups"]
    assert homo == [{"chain_ids": ["A", "B"], "polymer_type": "protein", "residues": 6}]
    hetero = facts(profiled(tmp_path, "hetero_dimer"))["identical_sequence_groups"]
    assert [group["chain_ids"] for group in hetero] == [["A"], ["B"]]


def test_protein_plus_dna_chains_are_typed_separately(tmp_path):
    value = facts(profiled(tmp_path, "protein_dna"))
    assert [(c["chain_id"], c["polymer_type"], c["dna_residues"]) for c in value["polymer_chains"]] == [
        ("A", "protein", 0), ("B", "dna", 4)]
    assert [c["chain_id"] for c in value["chain_breaks"]] == ["A"], "DNA is not evaluated for peptide breaks"
    p = Pdb()
    p.nucleotides("R", ["A", "U", "G"], z=0.0)
    rna = facts(profile_structure(p.write(tmp_path / "rna.pdb")))["polymer_chains"]
    assert [(c["polymer_type"], c["rna_residues"]) for c in rna] == [("rna", 3)]


def test_nmr_two_model_file(tmp_path):
    path, _ = nmr_two_models(tmp_path)
    first, second = profile_structure(path), profile_structure(path, model_index=1)
    assert facts(first)["model_count"] == 2 and facts(first)["experimental_method"] == ["SOLUTION NMR"]
    assert second["coordinate"]["selected_model"] == 1
    assert facts(second)["polymer_chains"] == facts(first)["polymer_chains"]
    with pytest.raises(InputError, match="outside 0..1"):
        profile_structure(path, model_index=2)


def test_insertion_codes_are_listed_and_are_not_numbering_gaps(tmp_path):
    value = facts(profiled(tmp_path, "insertion_codes"))
    assert value["insertion_codes"] == ["H:52A"]
    assert value["unresolved_stretches"] == [{"chain_id": "H", "numbering_gaps": []}]


def test_numbering_gap_and_chain_break_are_reported_per_chain(tmp_path):
    value = facts(profiled(tmp_path, "numbering_gap"))
    assert value["unresolved_stretches"] == [
        {"chain_id": "A", "numbering_gaps": [{"after": "A:3", "before": "A:10", "numbers_skipped": 6}]}]
    assert value["chain_breaks"] == [{"chain_id": "A", "peptide_breaks": 1, "after": ["A:3"]}]


def test_every_modified_residue_is_found_with_how_run_reads_it(tmp_path):
    path, _ = modified_residues(tmp_path)
    document = profile_structure(path)
    value = facts(document)
    assert value["modified_residues"] == [
        {"component_id": "MLY", "polymer_kind": "amino_acid", "copies": 1, "locations": ["A:6"],
         "structqc_run_handling": "left_out"},
        {"component_id": "MSE", "polymer_kind": "amino_acid", "copies": 1, "locations": ["A:2"],
         "structqc_run_handling": "mapped_to_parent"},
        {"component_id": "SEP", "polymer_kind": "amino_acid", "copies": 1, "locations": ["A:4"],
         "structqc_run_handling": "mapped_to_parent"},
    ]
    assert value["polymer_chains"][0]["residues"] == 7
    assert value["hetero_groups"]["other_ligands"] == [], "a bonded modified residue is not a ligand"
    assert any("(MLY)" in w and "leaves them out" in w for w in document["warnings"])
    # The profile reads MLY as part of the chain, so it sees no break. `structqc run` leaves
    # MLY out today and counts the gap as a break (a known limit that changes only with a new
    # collection version); this test records the difference rather than hiding it.
    assert value["chain_breaks"][0]["peptide_breaks"] == 0
    assert analyze(path)["chain_summaries"][0]["chain_breaks"] == 1


def test_hetero_groups_split_water_ions_and_other_ligands(tmp_path):
    value = facts(profiled(tmp_path, "hetero_groups"))["hetero_groups"]
    assert value == {
        "water": [{"component_id": "HOH", "copies": 3, "chain_ids": ["A"]}],
        "ions": [{"component_id": "NA", "copies": 1, "chain_ids": ["A"]},
                 {"component_id": "ZN", "copies": 1, "chain_ids": ["A"]}],
        "other_ligands": [{"component_id": "GOL", "copies": 1, "chain_ids": ["A"]}],
    }


def test_predicted_style_file_records_header_marker_and_declared_provenance(tmp_path):
    document = profiled(tmp_path, "predicted_plddt")
    assert document["facts"]["prediction_markers"] == {
        "value": ["header names ALPHAFOLD"], "source": "detected",
        "evidence": "predictor names and ModelCIF categories in the file header; the file name is not used"}
    declared = document["facts"]["declared_provenance"]
    assert declared["source"] == "declared"
    assert declared["value"]["class"] == "predicted"
    assert declared["value"]["confidence_encoding"] == "plddt_in_bfactor"
    assert document["warnings"] == [], "a declared prediction agrees with the marker"
    assert "provenance" in document["input_sha256"]
    undeclared = profile_structure(tmp_path / "predicted_plddt.pdb")
    assert undeclared["facts"]["declared_provenance"]["source"] == "unknown"
    assert undeclared["warnings"] == [
        "prediction marker observed but not promoted to declared provenance: header names ALPHAFOLD"]


def test_file_name_alone_is_never_a_prediction_marker(tmp_path):
    p = Pdb()
    p.peptide("A", SEQUENCE)
    document = profile_structure(p.write(tmp_path / "AF-Q00000-F1-model_v4.pdb"))
    assert facts(document)["prediction_markers"] == []
    assert document["facts"]["declared_provenance"]["source"] == "unknown"
    assert document["warnings"] == []


def test_the_word_chain_in_a_header_is_not_a_predictor_name(tmp_path):
    p = Pdb(["COMPND   2 MOLECULE: SYNTHETIC PEPTIDE;", "COMPND   3 CHAIN: A;"])
    p.peptide("A", SEQUENCE)
    assert facts(profile_structure(p.write(tmp_path / "compnd.pdb")))["prediction_markers"] == []


def test_marker_with_an_experimental_declaration_is_a_warning(tmp_path):
    path, _ = predicted_plddt(tmp_path)
    document = profile_structure(path, provenance={"class": "experimental", "method": "X-ray diffraction"})
    assert document["warnings"] == [
        "declared experimental provenance conflicts with a prediction marker: header names ALPHAFOLD"]
    with pytest.raises(InputError, match="requires method"):
        profile_structure(path, provenance={"class": "experimental"})


def test_mmcif_method_and_two_character_chain_ids(tmp_path):
    value = facts(profiled(tmp_path, "mmcif_two_character_chains"))
    assert value["experimental_method"] == ["ELECTRON MICROSCOPY"]
    assert value["longest_chain_id"] == {"characters": 2, "chain_id": "AA"}
    assert value["identical_sequence_groups"] == [
        {"chain_ids": ["AA", "AB"], "polymer_type": "protein", "residues": 6}]


def test_modelcif_categories_are_a_marker_and_missing_method_is_unknown(tmp_path):
    document = profiled(tmp_path, "mmcif_modelcif")
    assert facts(document)["prediction_markers"] == ["mmCIF carries ModelCIF categories: _ma_qa_metric"]
    assert document["facts"]["experimental_method"] == {
        "value": None, "source": "unknown", "evidence": "no mmCIF _exptl.method in the file header"}


def test_reference_leading_residues_are_reported_as_exactly_that(tmp_path):
    reference = "GSGSGS" + SEQUENCE
    document = profiled(tmp_path, "homo_dimer", reference_sequence=reference, reference_id="synthetic")
    rows = facts(document)["reference_leading_residues"]
    assert rows == [
        {"chain_id": chain, "reference_length": 12, "reference_residues_before_first_mapped": 6,
         "first_mapped_reference_position": 7, "mapped_residues": 6, "identity_fraction": 1.0}
        for chain in ("A", "B")]
    assert "not as a signal peptide" in document["facts"]["reference_leading_residues"]["evidence"]
    assert document["facts"]["signal_peptide_length"]["source"] == "unknown", "never guessed"
    assert document["reference"] == {"id": "synthetic", "sequence_supplied": True}
    dna = facts(profiled(tmp_path, "protein_dna", reference_sequence=SEQUENCE))["reference_leading_residues"]
    assert [row["chain_id"] for row in dna] == ["A"], "only protein chains are aligned"


def test_declarations_are_recorded_only_when_given_and_are_checked(tmp_path):
    path, _ = single_chain(tmp_path)
    document = profile_structure(path, membrane_class="beta-barrel", protein_family=" ABL1 ",
                                 numbering_scheme="UniProt precursor", signal_peptide_length=0)
    assert {key: (document["facts"][key]["value"], document["facts"][key]["source"]) for key in DECLARED_ONLY} == {
        "membrane_class": ("beta-barrel", "declared"), "protein_family": ("ABL1", "declared"),
        "reference_numbering_scheme": ("UniProt precursor", "declared"), "signal_peptide_length": (0, "declared")}
    for bad in ({"membrane_class": "alpha"}, {"signal_peptide_length": -1}, {"signal_peptide_length": True},
                {"protein_family": ""}, {"protein_family": "two\nlines"}, {"numbering_scheme": "x" * 201}):
        with pytest.raises(InputError):
            profile_structure(path, **bad)


def test_cli_writes_byte_identical_profiles_without_paths(tmp_path):
    for name, builder in FIXTURES.items():
        folder = tmp_path / name
        folder.mkdir()
        path, kwargs = builder(folder)
        args = ["profile", "--structure", str(path)]
        if "provenance" in kwargs:
            provenance = folder / "provenance.json"
            provenance.write_text(json.dumps(kwargs["provenance"]), encoding="utf-8")
            args += ["--provenance", str(provenance)]
        assert main(args + ["--out", str(folder / "first")]) == 0
        assert main(args + ["--out", str(folder / "second")]) == 0
        first = (folder / "first" / PROFILE_FILE).read_bytes()
        assert first == (folder / "second" / PROFILE_FILE).read_bytes(), name
        assert [p.name for p in (folder / "first").iterdir()] == [PROFILE_FILE]
        assert str(tmp_path) not in first.decode("utf-8")
        assert json.loads(first) == profile_structure(path, **kwargs)


def test_cli_declarations_and_refusals(tmp_path, capsys):
    path, _ = single_chain(tmp_path)
    fasta = tmp_path / "reference.fasta"
    fasta.write_text(">sp|P00000|SYNTH\nGSGSGS" + SEQUENCE + "\n", encoding="utf-8")
    assert main(["profile", "--structure", str(path), "--reference-fasta", str(fasta),
                 "--membrane-class", "none", "--protein-family", "ABL1", "--numbering-scheme", "mature",
                 "--signal-peptide-length", "21", "--out", str(tmp_path / "out")]) == 0
    written = json.loads((tmp_path / "out" / PROFILE_FILE).read_text(encoding="utf-8"))
    assert written["facts"]["signal_peptide_length"] == {"value": 21, "source": "declared",
                                                         "evidence": "declared by the user"}
    assert written["reference"]["id"] == "P00000"
    assert written["facts"]["reference_leading_residues"]["value"][0]["reference_residues_before_first_mapped"] == 6
    assert main(["profile", "--structure", str(path), "--signal-peptide-length", "-3",
                 "--out", str(tmp_path / "bad")]) == 2
    assert "signal-peptide length" in capsys.readouterr().err
    with pytest.raises(SystemExit):
        main(["profile", "--structure", str(path), "--membrane-class", "alpha", "--out", str(tmp_path / "bad")])
    assert main(["profile", "--structure", str(tmp_path / "missing.pdb"), "--out", str(tmp_path / "bad")]) == 2


def test_profile_leaves_structqc_run_outputs_untouched(tmp_path):
    path, _ = modified_residues(tmp_path)
    out = tmp_path / "out"
    assert main(["run", "--structure", str(path), "--out", str(out)]) == 1  # unknown provenance
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    assert main(["profile", "--structure", str(path), "--out", str(out)]) == 0
    after = {p.name: p.read_bytes() for p in out.iterdir()}
    assert set(after) == set(before) | {PROFILE_FILE}
    assert {name: after[name] for name in before} == before
