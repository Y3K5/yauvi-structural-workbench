"""Read-only structure profile: say what kind of structure file this is.

``structqc profile`` describes a coordinate file without judging it. Every fact has a
value, a source (``detected`` from the file, ``declared`` by the user, or ``unknown``)
and the evidence it came from. A fact whose source is ``unknown`` has a null value.

The file is read with the same parser and the same residue selection as
``structqc run``; nothing here changes ``structqc run`` or any of its outputs.
Membrane class, protein family, numbering scheme and signal-peptide length are
never inferred: they are recorded only when the user declares them.
Field-by-field explanation: ``schemas/structure_profile.md`` in the source tree.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
import re
from typing import Any, Mapping

import Bio
import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from . import __version__
from .core import (
    AA3, MODIFIED_PARENTS, NUCLEIC_ACIDS, InputError, _coordinate_residues, _json_sha256, _parser,
    _file_notes, _header_notes, _place_chain, _polymers, _provenance, _sequence_letter, _write_json, sha256,
)

PROFILE_SCHEMA_VERSION = "1.0"
PROFILE_FILE = "STRUCTURE_PROFILE.json"
MEMBRANE_CLASSES = ("none", "alpha-helical", "beta-barrel", "unknown")
DNA = frozenset({"DA", "DC", "DG", "DT", "DU", "DI", "DN"})
RNA = frozenset(NUCLEIC_ACIDS - DNA)
WATER = frozenset({"HOH", "DOD", "WAT", "H2O", "D2O", "TIP3", "SOL"})
# Monatomic ion component IDs. Anything else, including polyatomic ions such as
# sulfate (SO4) and phosphate (PO4), is reported under other ligands.
IONS = frozenset({
    "LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA",
    "MN", "MN3", "FE", "FE2", "CO", "3CO", "NI", "3NI", "CU", "CU1", "ZN", "CD", "HG",
    "PB", "AL", "GA", "TL", "AG", "AU", "PT", "PD", "IR", "OS", "CR", "V",
    "LA", "CE", "SM", "EU", "GD", "TB", "YB", "LU",
    "F", "CL", "BR", "IOD",
})
# The predictor names `structqc run` looks for, matched as whole names so that,
# for example, the word CHAIN in a PDB COMPND record is not read as CHAI.
PREDICTOR_NAMES = re.compile(r"(?<![A-Z])(ALPHAFOLD|COLABFOLD|OPENFOLD|CHAI|BOLTZ|ESMFOLD|ROSETTAFOLD)(?![A-Z])")
PDB_COORDINATE_RECORDS = ("ATOM  ", "HETATM", "MODEL ")
LINK_ANGSTROM = 2.0  # the bond-length cut-off `structqc run` uses to admit a linked residue
BREAK_ANGSTROM = 2.5  # the C-N distance `structqc run` counts as a chain break
LIMITATIONS = [
    "A profile describes what the file contains; it does not establish native structure, "
    "biological assembly, membrane topology or function.",
    "Membrane class, protein family, reference numbering scheme and signal-peptide length are "
    "recorded only when declared; they are never inferred from coordinates.",
    "Prediction markers come from the file header only; the file name is never used. A marker "
    "is not provenance: only a declaration sets declared_provenance.",
    "Unresolved stretches are read from gaps in residue numbering; residues missing at chain "
    "ends, and the header's missing-residue records, are not read in this version.",
    "Ions are monatomic ion component IDs on a fixed list; polyatomic ions such as sulfate are "
    "reported as other ligands.",
    "Chain, residue and atom facts describe one model: coordinate.selected_model.",
]


def _fact(value: Any, source: str, evidence: str) -> dict[str, Any]:
    return {"value": value if source != "unknown" else None, "source": source, "evidence": evidence}


def _unknown(evidence: str) -> dict[str, Any]:
    return _fact(None, "unknown", evidence)


def _name(residue) -> str:
    return residue.resname.strip().upper()


def _location(chain_id: str, residue) -> str:
    _, number, insertion = residue.id
    return f"{chain_id}:{int(number)}{str(insertion).strip()}"


def _close(a, b) -> bool:
    return float(np.linalg.norm(a.coord - b.coord)) <= LINK_ANGSTROM


def _linked(candidate, polymer) -> bool:
    """A residue joined to the polymer by a peptide or phosphodiester bond."""
    atoms = candidate.child_dict
    if {"N", "CA", "C"}.issubset(atoms):
        for other in polymer:
            if ("C" in other and _close(other["C"], candidate["N"])) or (
                    "N" in other and _close(candidate["C"], other["N"])):
                return True
    if "P" in atoms or "O3'" in atoms:
        for other in polymer:
            if ("P" in atoms and "O3'" in other and _close(other["O3'"], candidate["P"])) or (
                    "O3'" in atoms and "P" in other and _close(candidate["O3'"], other["P"])):
                return True
    return False


def _split_chain(chain) -> tuple[list[Any], list[Any]]:
    """Polymer residues (in file order) and everything else in one chain.

    Residues the file marks ATOM are polymer, except water. A HETATM residue is polymer
    when it is bonded into the chain, so every modified residue is found, not only the
    five that `structqc run` maps to a parent.
    """
    rows = list(chain)
    polymer_ids = {r.get_full_id() for r in rows if r.id[0] == " " and _name(r) not in WATER}
    candidates = [r for r in rows if r.id[0] not in (" ", "W") and _name(r) not in WATER]
    changed = True
    while changed:
        changed = False
        accepted = [r for r in rows if r.get_full_id() in polymer_ids]
        for residue in candidates:
            if residue.get_full_id() not in polymer_ids and _linked(residue, accepted):
                polymer_ids.add(residue.get_full_id())
                changed = True
    return ([r for r in rows if r.get_full_id() in polymer_ids],
            [r for r in rows if r.get_full_id() not in polymer_ids])


def _kind(residue) -> str:
    name = _name(residue)
    if name in AA3:
        return "amino_acid"
    if name in DNA:
        return "dna"
    if name in RNA:
        return "rna"
    atoms = residue.child_dict
    if {"N", "CA", "C"}.issubset(atoms):
        return "amino_acid"
    if "P" in atoms or "O3'" in atoms or "C1'" in atoms:
        return "nucleotide"
    return "unknown"


def _polymer_type(kinds: list[str]) -> str:
    present = sorted({{"amino_acid": "protein", "dna": "dna", "rna": "rna"}[k] for k in kinds
                      if k in ("amino_acid", "dna", "rna")})
    if len(present) == 1:
        return present[0]
    return "mixed" if present else "other"


def _header_text(path: Path, fmt: str) -> str:
    """The non-coordinate part of the file: PDB records before the first coordinate
    record, or mmCIF text before the atom_site category."""
    text = path.read_text(encoding="utf-8", errors="replace")
    if fmt == "mmcif":
        index = text.find("\n_atom_site.")
        return text if index < 0 else text[:index]
    lines = []
    for line in text.splitlines():
        if line.startswith(PDB_COORDINATE_RECORDS):
            break
        lines.append(line)
    return "\n".join(lines)


def _mmcif_values(document: Mapping[str, Any], key: str) -> list[str]:
    values = document.get(key, [])
    values = [values] if isinstance(values, str) else list(values)
    return [str(v).strip() for v in values if str(v).strip() not in ("", "?", ".")]


def _experimental_method(header: str, fmt: str, cif: Mapping[str, Any] | None) -> dict[str, Any]:
    methods: list[str] = []
    if fmt == "mmcif":
        candidates, record = _mmcif_values(cif or {}, "_exptl.method"), "mmCIF _exptl.method"
    else:
        joined = " ".join(line[10:80] for line in header.splitlines() if line.startswith("EXPDTA"))
        candidates, record = [part.strip() for part in joined.split(";")], "PDB EXPDTA record"
    for method in candidates:
        if method and method not in methods:
            methods.append(method)
    if not methods:
        return _unknown(f"no {record} in the file header")
    return _fact(methods, "detected", f"{record}, as written in the file")


def _prediction_markers(header: str, fmt: str, cif: Mapping[str, Any] | None) -> list[str]:
    markers = [f"header names {name}" for name in sorted(set(PREDICTOR_NAMES.findall(header.upper())))]
    if fmt == "mmcif":
        categories = sorted({key.split(".")[0] for key in (cif or {}) if key.startswith("_ma_")})
        if categories:
            markers.append("mmCIF carries ModelCIF categories: " + ", ".join(categories))
    return markers


def _components(residues: list[tuple[str, Any]]) -> list[dict[str, Any]]:
    grouped: dict[str, set[str]] = {}
    copies: dict[str, int] = {}
    for chain_id, residue in residues:
        name = _name(residue)
        grouped.setdefault(name, set()).add(chain_id)
        copies[name] = copies.get(name, 0) + 1
    return [{"component_id": name, "copies": copies[name], "chain_ids": sorted(grouped[name])}
            for name in sorted(grouped)]


def _declared_text(value: Any, label: str) -> str:
    text = str(value).strip()
    if not text or len(text) > 200 or any(ord(char) < 32 for char in text):
        raise InputError(f"{label} must be one line of 1 to 200 characters")
    return text


def _declared_positions(cif: Mapping[str, Any] | None) -> tuple[dict[Any, dict[str, Any]], dict[str, str]]:
    """The position labels and whole sequences a mmCIF file states for itself."""
    if cif is None:
        return {}, {}
    rows = lambda name: [cif[name]] if isinstance(cif.get(name), str) else list(cif.get(name, []))
    identities: dict[Any, dict[str, Any]] = {}
    for chain, number, code, label, entity in zip(*(rows("_atom_site." + n) for n in (
            "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "label_seq_id", "label_entity_id"))):
        if number.lstrip("-").isdigit():
            identities.setdefault((chain, int(number), code.replace("?", "").replace(".", "")),
                                  {"label_seq_id": int(label) if label.isdigit() else None, "entity_id": entity})
    return identities, _polymers(*(rows("_entity_poly_seq." + n) for n in ("entity_id", "num", "mon_id")))


def profile_structure(
    structure_path: str | Path,
    *,
    model_index: int = 0,
    reference_sequence: str | None = None,
    reference_id: str | None = None,
    provenance: Mapping[str, Any] | None = None,
    membrane_class: str | None = None,
    protein_family: str | None = None,
    numbering_scheme: str | None = None,
    signal_peptide_length: int | None = None,
    file_name: str | None = None,
) -> dict[str, Any]:
    """Describe one structure file. ``file_name`` supplies the name and format when the
    path itself has none (a content-addressed copy)."""
    path = Path(structure_path)
    if not path.is_file():
        raise InputError(f"structure not found: {path}")
    if membrane_class is not None and membrane_class not in MEMBRANE_CLASSES:
        raise InputError(f"membrane class must be one of {list(MEMBRANE_CLASSES)}")
    if signal_peptide_length is not None and (
            isinstance(signal_peptide_length, bool) or not isinstance(signal_peptide_length, int)
            or signal_peptide_length < 0):
        raise InputError("signal-peptide length must be a whole number, 0 or more")
    family = None if protein_family is None else _declared_text(protein_family, "protein family")
    scheme = None if numbering_scheme is None else _declared_text(numbering_scheme, "numbering scheme")
    try:
        structure, fmt = _parser(path, file_name)
    except Exception as exc:
        raise InputError(f"structure cannot be parsed: {type(exc).__name__}: {exc}") from exc
    models = list(structure.get_models())
    if not models:
        raise InputError("structure contains no models")
    if model_index < 0 or model_index >= len(models):
        raise InputError(f"model index {model_index} is outside 0..{len(models) - 1}")
    model = models[model_index]
    chains = sorted(model, key=lambda item: str(item.id))
    if not chains:
        raise InputError("selected model contains no chains")
    declared_prov = None if provenance is None else _provenance(provenance, path)[0]
    header = _header_text(path, fmt)
    cif = MMCIF2Dict(str(path)) if fmt == "mmcif" else None
    where = f"model index {model_index} ({len(models)} in the file), as the StructQC parser reads it"

    polymer_rows, groups, insertions, gaps, breaks, leading = [], {}, [], [], [], []
    modified: dict[tuple[str, str, str], list[str]] = {}
    hetero: dict[str, list[tuple[str, Any]]] = {"water": [], "ions": [], "other_ligands": []}
    for chain in chains:
        chain_id = str(chain.id)
        polymer, others = _split_chain(chain)
        for residue in others:
            name = _name(residue)
            bucket = "water" if name in WATER or residue.id[0] == "W" else "ions" if name in IONS else "other_ligands"
            hetero[bucket].append((chain_id, residue))
        if not polymer:
            continue
        kinds = [_kind(r) for r in polymer]
        polymer_type = _polymer_type(kinds)
        polymer_rows.append({
            "chain_id": chain_id, "polymer_type": polymer_type, "residues": len(polymer),
            "amino_acid_residues": kinds.count("amino_acid"), "dna_residues": kinds.count("dna"),
            "rna_residues": kinds.count("rna"),
            "other_polymer_residues": kinds.count("nucleotide") + kinds.count("unknown"),
        })
        groups.setdefault((polymer_type, tuple(_name(r) for r in polymer)), []).append(chain_id)
        insertions += [_location(chain_id, r) for r in polymer if str(r.id[2]).strip()]

        read_by_run = {r.get_full_id() for r in _coordinate_residues(chain)}
        for residue, kind in zip(polymer, kinds):
            name = _name(residue)
            if name in AA3 or name in NUCLEIC_ACIDS:
                continue
            handling = ("left_out" if residue.get_full_id() not in read_by_run
                        else "mapped_to_parent" if residue.resname.upper() in MODIFIED_PARENTS else "kept_as_unknown")
            polymer_kind = "amino_acid" if kind == "amino_acid" else "nucleotide" if kind == "nucleotide" else "unknown"
            modified.setdefault((name, polymer_kind, handling), []).append(_location(chain_id, residue))

        chain_gaps = []
        for previous, current in zip(polymer, polymer[1:]):
            skipped = int(current.id[1]) - int(previous.id[1]) - 1
            if skipped > 0:
                chain_gaps.append({"after": _location(chain_id, previous), "before": _location(chain_id, current),
                                   "numbers_skipped": skipped})
        gaps.append({"chain_id": chain_id, "numbering_gaps": chain_gaps})

        amino = [r for r, kind in zip(polymer, kinds) if kind == "amino_acid"]
        if amino:
            after, previous_c, previous = [], None, None
            for residue in amino:
                if previous_c is not None and "N" in residue and float(
                        np.linalg.norm(previous_c.coord - residue["N"].coord)) > BREAK_ANGSTROM:
                    after.append(_location(chain_id, previous))
                previous_c = residue["C"] if "C" in residue else None
                previous = residue
            breaks.append({"chain_id": chain_id, "peptide_breaks": len(after), "after": after})

        if reference_sequence is not None:
            coordinates = _coordinate_residues(chain)
            observed = "".join(_sequence_letter(r) for r in coordinates)
            if observed:
                mapping, summary, _, _ = _place_chain(chain_id, coordinates, observed, reference_sequence, *_declared_positions(cif),
                                                        _header_notes(path.read_text(encoding="utf-8", errors="replace")) if cif is None else _file_notes(
                                                            lambda name: [cif[name]] if isinstance(cif.get(name), str) else list(cif.get(name, []))))
                first = min(mapping.values()) if mapping else None
                leading.append({
                    "chain_id": chain_id, "reference_length": len(reference_sequence),
                    "reference_residues_before_first_mapped": None if first is None else first - 1,
                    "first_mapped_reference_position": first,
                    "mapped_residues": int(summary["mapped_residues"]),
                    "identity_fraction": float(summary["identity_fraction"]),
                })

    markers = _prediction_markers(header, fmt, cif)
    warnings: list[str] = []
    if markers and declared_prov is not None and declared_prov["class"] == "experimental":
        warnings.append("declared experimental provenance conflicts with a prediction marker: " + "; ".join(markers))
    elif markers and (declared_prov is None or declared_prov["class"] == "unknown"):
        warnings.append("prediction marker observed but not promoted to declared provenance: " + "; ".join(markers))
    for handling, phrase in (("left_out", "leaves them out of the residue map"),
                             ("kept_as_unknown", "reads them as unknown amino acids (X)")):
        names = sorted({name for (name, _, h) in modified if h == handling})
        if names:
            count = sum(len(v) for (_, _, h), v in modified.items() if h == handling)
            warnings.append(
                f"{count} modified polymer residue(s) ({', '.join(names)}) that structqc run {phrase}; "
                f"it maps only {', '.join(sorted(MODIFIED_PARENTS))} to a parent residue")

    longest = max(len(str(c.id)) for c in chains)
    no_reference = "no reference sequence supplied"
    never = "not declared; never inferred from coordinates"
    facts = {
        "polymer_chains": _fact(polymer_rows, "detected",
                                f"residue names and polymer bonds in {where}; HETATM residues bonded into a chain count as polymer"),
        "identical_sequence_groups": _fact(
            [{"chain_ids": ids, "polymer_type": key[0], "residues": len(key[1])}
             for key, ids in sorted(groups.items(), key=lambda item: item[1])],
            "detected", f"chains whose resolved residue names are identical, in order, in {where}; "
                        "copies of one molecule with different unresolved ends fall into different groups"),
        "model_count": _fact(len(models), "detected", "models read by the StructQC parser"),
        "experimental_method": _experimental_method(header, fmt, cif),
        "prediction_markers": _fact(markers, "detected",
                                    "predictor names and ModelCIF categories in the file header; the file name is not used"),
        "insertion_codes": _fact(sorted(insertions), "detected", f"polymer residue numbers carrying an insertion code in {where}"),
        "modified_residues": _fact(
            [{"component_id": name, "polymer_kind": kind, "copies": len(locs), "locations": sorted(locs),
              "structqc_run_handling": handling}
             for (name, kind, handling), locs in sorted(modified.items())],
            "detected", f"polymer residues with a non-standard component ID in {where}, "
                        "and how structqc run reads each today"),
        "hetero_groups": _fact({bucket: _components(rows) for bucket, rows in hetero.items()}, "detected",
                               f"residues not bonded into a polymer in {where}, sorted by component ID into water, "
                               "monatomic ions on a fixed list, and other ligands"),
        "unresolved_stretches": _fact(gaps, "detected",
                                      f"gaps in residue numbering between consecutive polymer residues in {where}"),
        "chain_breaks": _fact(breaks, "detected",
                              f"peptide C-N distance over {BREAK_ANGSTROM} A between consecutive amino-acid residues in {where}, "
                              "including modified residues that structqc run leaves out; DNA and RNA are not evaluated"),
        "atom_count": _fact(sum(1 for _ in model.get_atoms()), "detected",
                            f"atoms in {where}; each alternate-location atom counted once"),
        "longest_chain_id": _fact({"characters": longest,
                                   "chain_id": sorted(str(c.id) for c in chains if len(str(c.id)) == longest)[0]},
                                  "detected", f"chain identifiers in {where}; the PDB format holds one character"),
        "reference_leading_residues": (
            _unknown(no_reference) if reference_sequence is None else _fact(
                leading, "detected",
                "global alignment of the reference to each protein chain's residues as structqc run --per-chain reads them; "
                "reference residues before the first mapped position, reported as exactly that and not as a signal peptide")),
        "declared_provenance": (_unknown("no provenance declaration supplied") if declared_prov is None
                                else _fact(declared_prov, "declared", "provenance JSON supplied by the user")),
        "membrane_class": (_unknown(never) if membrane_class is None
                           else _fact(membrane_class, "declared", "declared by the user")),
        "protein_family": (_unknown(never) if family is None else _fact(family, "declared", "declared by the user")),
        "reference_numbering_scheme": (_unknown(never) if scheme is None
                                       else _fact(scheme, "declared", "declared by the user")),
        "signal_peptide_length": (_unknown(never) if signal_peptide_length is None
                                  else _fact(signal_peptide_length, "declared", "declared by the user")),
    }
    return {
        "schema_id": "structure_profile",
        "schema_version": PROFILE_SCHEMA_VERSION,
        "module_id": "structure_quality",
        "producer": {"package": "structqc", "version": __version__, "command": "profile",
                     "parser": {"backend": "biopython", "biopython_version": Bio.__version__}},
        "coordinate": {"file_name": file_name or path.name, "sha256": sha256(path), "format": fmt,
                       "selected_model": model_index},
        "input_sha256": {
            "structure": sha256(path),
            **({"reference_sequence": hashlib.sha256(reference_sequence.encode("ascii")).hexdigest()}
               if reference_sequence is not None else {}),
            **({"provenance": _json_sha256(dict(provenance))} if provenance is not None else {}),
        },
        "reference": {"id": reference_id or "", "sequence_supplied": reference_sequence is not None},
        "facts": facts,
        "warnings": warnings,
        "limitations": list(LIMITATIONS),
    }


def write_profile(out_dir: str | Path, document: Mapping[str, Any]) -> Path:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    target = out / PROFILE_FILE
    _write_json(target, document)
    return target
