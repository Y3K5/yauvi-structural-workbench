from __future__ import annotations

import copy
import csv
import hashlib
import importlib.util
import json
import platform
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any, Iterable, Mapping

import Bio
import numpy as np
import scipy
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial import cKDTree

# Bio.PDB.SASA arrived in Biopython 1.79 and this package declares biopython>=1.81.
# The offline install recipe used in this workspace passes --no-deps, which does not
# enforce a floor, so an older Biopython reaches this import and raises a bare
# ModuleNotFoundError naming a submodule -- which reads like a broken package rather
# than an unmet requirement. Say which floor was missed and what was found instead.
# The engines already record Bio.__version__ into their run records; the gap this
# closes is that none of them compared it.
try:
    from Bio.PDB.SASA import ShrakeRupley
except ModuleNotFoundError as exc:  # pragma: no cover - environment-dependent
    import Bio

    raise ImportError(
        f"assembly-context requires biopython>=1.81 for Bio.PDB.SASA; "
        f"found biopython {Bio.__version__}. A --no-deps install does not enforce "
        f"declared floors: run `python3 tools/run_structural_workbench_tests.py`, "
        f"whose preflight checks every pyproject floor and fails closed."
    ) from exc

SCHEMA_VERSION = "1.0"
RELATIONSHIPS = {"exact_protein", "homolog_assembly", "architecture_analogy", "unresolved"}
CONTACT_CUTOFF_A = 5.0

# What counts as a contact or as surface. Leaving the choice out keeps the behaviour
# every earlier result was produced with, and writes nothing new into the output.
# Naming a scope, even "as_read", records it in config, methods and atom_selection.
ATOM_SCOPES = {
    "as_read": (
        "contacts: every atom except hydrogen and deuterium, so waters, ligands, metals and ions "
        "count; surface: every atom the SASA backend reads (the FreeSASA command line skips HETATM "
        "records and hydrogens by default; Biopython uses every atom in the file)"
    ),
    "no_waters": (
        "contacts and surface: every atom except hydrogen, deuterium and water; ligands, metals and "
        "ions are kept"
    ),
    "polymer_only": (
        "contacts and surface: amino-acid and nucleotide residues only (ATOM records, plus HETATM "
        "residues whose name is a modified amino acid or nucleotide); no hydrogen, deuterium, water, "
        "ligand, metal or ion"
    ),
}
WATER_NAMES = frozenset({"HOH", "WAT", "H2O", "DOD", "D2O"})
try:
    from Bio.Data.PDBData import nucleic_letters_3to1_extended, protein_letters_3to1_extended

    MODIFIED_POLYMER_NAMES = frozenset(protein_letters_3to1_extended) | frozenset(nucleic_letters_3to1_extended)
except ImportError:  # pragma: no cover - Biopython older than 1.80
    MODIFIED_POLYMER_NAMES = frozenset()
PEPTIDE_BREAK_A = 2.0      # C(i)-N(i+1); a peptide bond is about 1.33 A
NUCLEIC_BREAK_A = 2.0      # O3'(i)-P(i+1); a phosphodiester bond is about 1.6 A
CA_BREAK_A = 4.2           # CA(i)-CA(i+1) when backbone C or N is absent; trans peptide about 3.8 A


class InputError(RuntimeError):
    pass


def sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _json_sha256(value: Any) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def read_json(path: str | Path) -> Any:
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise InputError(f"cannot read JSON {path}: {exc}") from exc


def _mark_polymer_residues(structure, data) -> None:
    """Record chain membership as the mmCIF file states it.

    A free amino acid can carry an ordinary residue name, and a modified residue inside a
    chain can carry an unlisted one, so a name cannot settle it. label_seq_id can: it is
    blank for anything outside the polymer. A file that leaves it blank for every atom says
    nothing about membership, and the name rule is kept for it.
    """
    polymer = {int(serial) for serial, label in zip(data.get("_atom_site.id", []), data.get("_atom_site.label_seq_id", []))
               if label not in {".", "?"}}
    if polymer:
        for residue in structure.get_residues():
            residue.xtra["polymer"] = any(atom.serial_number in polymer for atom in residue)


def _load(path: Path):
    try:
        parser = MMCIFParser(QUIET=True) if path.name.lower().endswith((".cif", ".mmcif")) else PDBParser(QUIET=True)
        structure = parser.get_structure("assembly", str(path))
        if isinstance(parser, MMCIFParser):
            _mark_polymer_residues(structure, parser._mmcif_dict)
        model = next(structure.get_models())
        return structure, model
    except Exception as exc:
        raise InputError(f"cannot parse {path.name}: {type(exc).__name__}: {exc}") from exc


def _model_number(model, position: int) -> int:
    # The number written in the file (PDB MODEL, mmCIF pdbx_PDB_model_num). A file with
    # no model records has one model, which Biopython numbers 0; call it model 1.
    serial = getattr(model, "serial_num", None)
    return int(serial) if serial else position + 1


def _select_model(structure, first_model, path: Path, model_number: int | None) -> tuple[Any, int, dict[str, Any]]:
    """Pick the model to read and describe the choice.

    Without a declared model the first one is read, as before. The description is
    written into the output only when the file holds more than one model or a model
    was declared, so a single-model run is unchanged.
    """
    models = list(structure.get_models())
    numbers = [_model_number(model, i) for i, model in enumerate(models)]
    if model_number is None:
        model, index = first_model, 0
    else:
        if model_number not in numbers:
            raise InputError(
                f"model {model_number} is not in {path.name}; models present: "
                + ", ".join(str(n) for n in numbers)
            )
        index = numbers.index(model_number)
        model = models[index]
    record = {
        "model_count": len(models),
        "selected_model": numbers[index],
        "selection": "first_model_by_default" if model_number is None else "declared",
    }
    return model, index, record


def _expanded_assembly(path: Path, assembly_id: str | None, model_number: int | None = None) -> tuple[Any, Any, dict[str, Any]]:
    """Load coordinates and apply a declared mmCIF biological-assembly recipe.

    Deposited biological-assembly files are often already expanded.  We retain
    them when applying the selected Gemmi recipe would not increase the model's
    atom or chain count.  An asymmetric unit with a non-trivial recipe is
    expanded with deterministic ``AddNumber`` copy names (A1, A2, ...).
    """
    structure, first_model = _load(path)
    model, model_index, model_record = _select_model(structure, first_model, path, model_number)
    result = {
        "operator_backend": "not_required",
        "operator_state": "not_declared",
        "requested_assembly_id": assembly_id,
        "observed_chain_count_before": len(list(model)),
        "observed_atom_count_before": len(list(model.get_atoms())),
        "chain_copies": [
            {"copy_chain_id": str(chain.id), "source_chain_id": str(chain.id), "copy_index": 1}
            for chain in model
        ],
        # Private hand-over to analyze(), which removes it before anything is written.
        "_model_selection": model_record,
    }
    if not path.name.lower().endswith((".cif", ".mmcif")):
        return structure, model, result
    if importlib.util.find_spec("gemmi") is None:
        metadata = _assembly_metadata(path, assembly_id)
        if metadata["operator_expressions"]:
            raise InputError("mmCIF assembly operators require the declared Gemmi runtime")
        return structure, model, result
    try:
        import gemmi  # type: ignore

        gemmi_structure = gemmi.read_structure(str(path), merge_chain_parts=True)
        if model_index >= len(gemmi_structure):
            raise InputError(f"Gemmi reads fewer models than Biopython in {path.name}")
        gemmi_model = gemmi_structure[model_index]
        assemblies = list(gemmi_structure.assemblies)
        if not assemblies:
            result["operator_backend"] = "gemmi"
            return structure, model, result
        if assembly_id:
            selected = next((item for item in assemblies if str(item.name) == str(assembly_id)), None)
            if selected is None:
                raise InputError(
                    f"assembly_id {assembly_id!r} is not declared; available: "
                    + ", ".join(sorted(str(item.name) for item in assemblies))
                )
        elif len(assemblies) == 1:
            selected = assemblies[0]
        else:
            raise InputError("mmCIF declares multiple biological assemblies; select assembly_id explicitly")
        expanded = gemmi.make_assembly(
            selected, gemmi_model, gemmi.HowToNameCopiedChain.AddNumber
        )
        before_atoms = int(gemmi_model.count_atom_sites())
        after_atoms = int(expanded.count_atom_sites())
        before_chains = len(list(gemmi_model))
        after_chains = len(list(expanded))
        result.update({
            "operator_backend": "gemmi",
            "selected_assembly_id": str(selected.name),
            "candidate_chain_count": after_chains,
            "candidate_atom_count": after_atoms,
        })
        if after_atoms <= before_atoms and after_chains <= before_chains:
            result["operator_state"] = "already_expanded_or_identity"
            return structure, model, result

        expanded_structure = gemmi.Structure()
        expanded_structure.name = f"assembly_{selected.name}"
        expanded_structure.add_model(expanded)
        with tempfile.TemporaryDirectory(prefix="yauvi-assembly-") as temp_dir:
            expanded_path = Path(temp_dir) / "expanded.cif"
            expanded_structure.make_mmcif_document().write_file(str(expanded_path))
            parsed = MMCIFParser(QUIET=True).get_structure("expanded_assembly", str(expanded_path))
            expanded_model = next(parsed.get_models())
        copy_rows = []
        counters: dict[str, int] = {}
        for chain in expanded_model:
            copy_chain = str(chain.id)
            match = re.match(r"^(.*?)([1-9][0-9]*)$", copy_chain)
            source_chain = match.group(1) if match and match.group(1) else copy_chain
            counters[source_chain] = counters.get(source_chain, 0) + 1
            copy_rows.append({
                "copy_chain_id": copy_chain,
                "source_chain_id": source_chain,
                "copy_index": counters[source_chain],
            })
        result.update({
            "operator_state": "applied",
            "observed_chain_count_after": len(copy_rows),
            "observed_atom_count_after": len(list(expanded_model.get_atoms())),
            "chain_copies": copy_rows,
        })
        return parsed, expanded_model, result
    except InputError:
        raise
    except Exception as exc:
        raise InputError(f"Gemmi assembly expansion failed: {type(exc).__name__}: {exc}") from exc


def _as_list(value: Any) -> list[str]:
    if value is None:
        return []
    return [str(value)] if isinstance(value, str) else [str(x) for x in value]


def _assembly_metadata(path: Path, assembly_id: str | None) -> dict[str, Any]:
    if not path.name.lower().endswith((".cif", ".mmcif")):
        return {"format": "pdb", "assembly_id": assembly_id, "operator_expressions": [], "asym_ids": []}
    try:
        doc = MMCIF2Dict(str(path))
    except Exception:
        return {"format": "mmcif", "assembly_id": assembly_id, "operator_expressions": [], "asym_ids": []}
    ids = _as_list(doc.get("_pdbx_struct_assembly_gen.assembly_id"))
    ops = _as_list(doc.get("_pdbx_struct_assembly_gen.oper_expression"))
    asym = _as_list(doc.get("_pdbx_struct_assembly_gen.asym_id_list"))
    rows = [
        {"assembly_id": ids[i] if i < len(ids) else "", "operator_expression": ops[i] if i < len(ops) else "",
         "asym_ids": sorted(x.strip() for x in (asym[i] if i < len(asym) else "").split(",") if x.strip())}
        for i in range(max(len(ids), len(ops), len(asym)))
    ]
    selected = [r for r in rows if not assembly_id or r["assembly_id"] == assembly_id]
    return {
        "format": "mmcif", "assembly_id": assembly_id,
        "operator_expressions": sorted({r["operator_expression"] for r in selected if r["operator_expression"]}),
        "asym_ids": sorted({c for r in selected for c in r["asym_ids"]}),
    }


def _heavy_atoms(chain) -> list[Any]:
    return [a for a in chain.get_atoms() if str(getattr(a, "element", "")).upper() not in {"H", "D"}]


def _is_hydrogen(atom) -> bool:
    return str(getattr(atom, "element", "")).upper() in {"H", "D"}


def _residue_class(residue) -> str:
    """water, polymer, or ligand_or_ion, from the mmCIF polymer labels, else the record type and the residue name."""
    flag = str(residue.id[0])
    name = str(residue.resname).strip().upper()
    if flag == "W" or name in WATER_NAMES:
        return "water"
    if "polymer" in residue.xtra:
        return "polymer" if residue.xtra["polymer"] else "ligand_or_ion"
    if flag == " " or name in MODIFIED_POLYMER_NAMES:
        return "polymer"
    return "ligand_or_ion"


def _scope_keeps_residue(residue, scope: str) -> bool:
    kind = _residue_class(residue)
    if scope == "no_waters":
        return kind != "water"
    if scope == "polymer_only":
        return kind == "polymer"
    return True


def _scoped_atoms(chain, scope: str | None) -> list[Any]:
    if scope in (None, "as_read"):
        return _heavy_atoms(chain)
    return [a for a in chain.get_atoms() if not _is_hydrogen(a) and _scope_keeps_residue(a.get_parent(), scope)]


def _scoped_copy(entity, scope: str):
    """A deep copy holding only the atoms the scope keeps (no hydrogen in any named scope)."""
    clone = copy.deepcopy(entity)
    for residue in list(clone.get_residues()):
        parent = residue.get_parent()
        if not _scope_keeps_residue(residue, scope):
            parent.detach_child(residue.id)
            continue
        for atom in list(residue):
            if _is_hydrogen(atom):
                residue.detach_child(atom.id)
        if len(residue) == 0:
            parent.detach_child(residue.id)
    return clone


def _atom_selection_record(model, scope: str) -> dict[str, Any]:
    removed = {"hydrogen": 0, "water": 0, "ligand_or_ion": 0}
    kept = 0
    for atom in model.get_atoms():
        residue = atom.get_parent()
        if scope != "as_read" and not _scope_keeps_residue(residue, scope):
            removed[_residue_class(residue)] += 1
        elif _is_hydrogen(atom):
            removed["hydrogen"] += 1
        else:
            kept += 1
    note = ("as_read keeps today's selection: hydrogens are left out of contacts only, and the "
            "surface backend decides what it reads" if scope == "as_read" else
            "the same atoms are used for contacts and for both surface calculations")
    return {"scope": scope, "rule": ATOM_SCOPES[scope], "assembly_atoms_kept_for_contacts": kept,
            "assembly_atoms_left_out_of_contacts": removed, "note": note}


def _residue_key(atom) -> tuple[str, int, str, str]:
    residue = atom.get_parent()
    chain = residue.get_parent()
    return str(chain.id), int(residue.id[1]), str(residue.id[2]).strip(), str(residue.resname)


def _contacts(left: list[Any], right: list[Any], cutoff: float) -> tuple[list[dict[str, Any]], str]:
    # In an installed Protein Platform, use the canonical geometry primitive.
    # Standalone packages must not require that sibling, so the independently
    # named cKDTree implementation provides the same Euclidean cutoff semantics.
    try:
        from yauvi_platform.modules.native import interface_geometry as ig  # type: ignore
        la = [ig.Atom(_residue_key(a)[0], _residue_key(a)[1], _residue_key(a)[2],
                      _residue_key(a)[3], a.name, str(a.element), *map(float, a.coord)) for a in left]
        ra = [ig.Atom(_residue_key(a)[0], _residue_key(a)[1], _residue_key(a)[2],
                      _residue_key(a)[3], a.name, str(a.element), *map(float, a.coord)) for a in right]
        pairs = ig.close_pairs(la, ra, cutoff)
        records = [
            {"subject": [a.chain, a.resseq, a.icode, a.resname],
             "partner": [b.chain, b.resseq, b.icode, b.resname], "distance_A": round(float(d), 6)}
            for a, b, d in pairs
        ]
        return records, "yauvi_interface_geometry"
    except (ImportError, AttributeError):
        pass
    if not left or not right:
        return [], "scipy_ckdtree"
    left_xyz = np.asarray([a.coord for a in left], dtype=float)
    right_xyz = np.asarray([a.coord for a in right], dtype=float)
    sparse = cKDTree(left_xyz).sparse_distance_matrix(cKDTree(right_xyz), cutoff, output_type="coo_matrix")
    records = [
        {"subject": list(_residue_key(left[int(i)])), "partner": list(_residue_key(right[int(j)])),
         "distance_A": round(float(d), 6)}
        for i, j, d in sorted(zip(sparse.row, sparse.col, sparse.data), key=lambda item: (int(item[0]), int(item[1])))
    ]
    return records, "scipy_ckdtree"


def _canonical_sasa_frame(model) -> tuple[np.ndarray, np.ndarray]:
    atoms = sorted(
        model.get_atoms(),
        key=lambda atom: (
            str(atom.get_parent().get_parent().id),
            str(atom.get_parent().id[0]), int(atom.get_parent().id[1]), str(atom.get_parent().id[2]),
            str(atom.name), str(atom.altloc),
        ),
    )
    if not atoms:
        raise InputError("SASA calculation requires at least one atom")
    coordinates = np.asarray([atom.coord for atom in atoms], dtype=float)
    origin = coordinates[0]
    offsets = coordinates - origin
    x_axis = next((row for row in offsets if np.linalg.norm(row) > 1e-8), np.asarray([1.0, 0.0, 0.0]))
    x_axis = x_axis / np.linalg.norm(x_axis)
    y_axis = None
    for row in offsets:
        candidate = row - np.dot(row, x_axis) * x_axis
        if np.linalg.norm(candidate) > 1e-8:
            y_axis = candidate / np.linalg.norm(candidate)
            break
    if y_axis is None:
        seed = np.eye(3)[int(np.argmin(np.abs(x_axis)))]
        candidate = seed - np.dot(seed, x_axis) * x_axis
        y_axis = candidate / np.linalg.norm(candidate)
    z_axis = np.cross(x_axis, y_axis)
    z_axis = z_axis / np.linalg.norm(z_axis)
    return origin, np.column_stack((x_axis, y_axis, z_axis))


def _apply_frame(entity, origin: np.ndarray, basis: np.ndarray) -> None:
    for atom in entity.get_atoms():
        atom.coord = np.asarray(atom.coord - origin, dtype=float) @ basis


_FREESASA_CHAIN_NAMES = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789"


def _freesasa_document(entity: Any, path: Path, hetatm: bool = False) -> dict[str, Any]:
    binary = shutil.which("freesasa")
    if not binary:
        raise InputError("FreeSASA runtime is unavailable")
    chains = [entity] if getattr(entity, "level", "") == "C" else list(entity.get_chains())
    chain_ids = [str(chain.id) for chain in chains]
    # FreeSASA reads chain names from the PDB file's one-character column. Biopython's
    # mmCIF writer omits the auth_comp_id/auth_atom_id columns FreeSASA 2.1.3 reads, so
    # FreeSASA finds no atoms and aborts ("Assertion failed: (radii)"). Instead, give
    # every chain a temporary one-character name, write PDB, and map the names back.
    restore: dict[str, str] = {}
    if any(len(chain_id) != 1 for chain_id in chain_ids):
        if len(chain_ids) > len(_FREESASA_CHAIN_NAMES):
            raise InputError(
                f"FreeSASA surface needs one-character chain names; {len(chain_ids)} chains "
                f"exceed the {len(_FREESASA_CHAIN_NAMES)} available"
            )
        for chain in chains:
            chain.id = "\x00" + str(chain.id)  # two steps, so no temporary name collides
        for chain, original, short in zip(chains, chain_ids, _FREESASA_CHAIN_NAMES):
            chain.id = short
            restore[short] = original
    actual_path = path.with_suffix(".pdb")
    writer = PDBIO()
    writer.set_structure(entity)
    writer.save(str(actual_path))
    if restore:  # leave the caller's chain names as they were
        for chain in chains:
            chain.id = "\x00" + str(chain.id)
        for chain, original in zip(chains, chain_ids):
            chain.id = original
    try:
        arguments = [binary, "--format=json", "--depth=chain", "--n-threads=1"]
        if hetatm:
            # Only a named atom scope asks for this: the scope has already chosen the
            # atoms, so FreeSASA must read the HETATM records it kept.
            arguments.append("--hetatm")
        arguments.append(str(actual_path))
        process = subprocess.run(
            arguments,
            capture_output=True, text=True, timeout=120, check=False,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        raise InputError(f"FreeSASA execution failed: {type(exc).__name__}: {exc}") from exc
    if process.returncode != 0:
        detail = (process.stderr or process.stdout).strip().splitlines()
        raise InputError("FreeSASA failed: " + (detail[-1][:240] if detail else "unknown error"))
    try:
        document = json.loads(process.stdout)
        result = document["results"][0]
        # FreeSASA 2.1.x emits ``structure``.  Retain the plural spelling as a
        # compatibility read for older adapter fixtures rather than pinning the
        # parser to one undocumented variation.
        structures = result.get("structure", result.get("structures"))
    except (KeyError, IndexError, TypeError, json.JSONDecodeError) as exc:
        raise InputError("FreeSASA did not return the expected JSON structure") from exc
    if not structures:
        raise InputError("FreeSASA returned no structure result")
    if restore:
        for structure in structures:
            for row in structure.get("chains", []):
                row["label"] = restore.get(str(row.get("label")), row.get("label"))
    return document


def _freesasa_structures(document: Mapping[str, Any]) -> Any:
    result = document["results"][0]
    return result.get("structure", result.get("structures"))


def _freesasa_total(document: Mapping[str, Any]) -> float:
    try:
        return float(_freesasa_structures(document)[0]["area"]["total"])
    except (KeyError, IndexError, TypeError, ValueError) as exc:
        raise InputError("FreeSASA JSON lacks a total surface area") from exc


def _freesasa_chain(document: Mapping[str, Any], chain_id: str) -> float:
    try:
        chains = _freesasa_structures(document)[0]["chains"]
        row = next(item for item in chains if str(item["label"]) == chain_id)
        return float(row["area"]["total"])
    except (KeyError, StopIteration, IndexError, TypeError, ValueError) as exc:
        raise InputError(f"FreeSASA JSON lacks subject chain {chain_id!r}") from exc


def _scoped_sasa(chain, model, backend: str, scope: str) -> tuple[float, float, str]:
    isolated = _scoped_copy(chain, scope)
    assembly = _scoped_copy(model, scope)
    if chain.id not in assembly or not list(assembly[chain.id].get_atoms()):
        raise InputError(f"atom scope {scope!r} leaves no atoms in subject chain {chain.id!r}")
    if backend != "biopython" and shutil.which("freesasa"):
        hetatm = any(str(r.id[0]) != " " for r in assembly.get_residues())
        with tempfile.TemporaryDirectory(prefix="yauvi-freesasa-") as temp_dir:
            isolated_doc = _freesasa_document(isolated, Path(temp_dir) / "isolated.pdb", hetatm)
            assembly_doc = _freesasa_document(assembly, Path(temp_dir) / "assembly.pdb", hetatm)
        return (
            _freesasa_total(isolated_doc),
            _freesasa_chain(assembly_doc, str(chain.id)),
            "freesasa_lee_richards_default_single_thread",
        )
    try:
        origin, basis = _canonical_sasa_frame(assembly)
        _apply_frame(isolated, origin, basis)
        _apply_frame(assembly, origin, basis)
        sr = ShrakeRupley(n_points=240)
        sr.compute(isolated, level="R")
        isolated_sasa = sum(float(getattr(r, "sasa", 0.0)) for r in isolated.get_residues())
        sr.compute(assembly, level="R")
        assembly_sasa = sum(float(getattr(r, "sasa", 0.0)) for r in assembly[chain.id].get_residues())
        return isolated_sasa, assembly_sasa, "biopython_shrake_rupley_240_canonical_frame"
    except Exception as exc:
        raise InputError(f"SASA calculation failed: {type(exc).__name__}: {exc}") from exc


def _sasa(chain, model, backend="auto", scope: str | None = None) -> tuple[float, float, str]:
    if backend not in {"auto", "freesasa", "biopython"}:
        raise InputError("Unknown SASA backend")
    if backend == "freesasa" and not shutil.which("freesasa"):
        raise InputError("Requested FreeSASA runtime is unavailable")
    if scope not in (None, "as_read"):
        return _scoped_sasa(chain, model, backend, scope)
    if backend != "biopython" and shutil.which("freesasa"):
        with tempfile.TemporaryDirectory(prefix="yauvi-freesasa-") as temp_dir:
            isolated_doc = _freesasa_document(copy.deepcopy(chain), Path(temp_dir) / "isolated.pdb")
            assembly_doc = _freesasa_document(copy.deepcopy(model), Path(temp_dir) / "assembly.pdb")
        return (
            _freesasa_total(isolated_doc),
            _freesasa_chain(assembly_doc, str(chain.id)),
            "freesasa_lee_richards_default_single_thread",
        )
    try:
        isolated = copy.deepcopy(chain)
        assembly = copy.deepcopy(model)
        origin, basis = _canonical_sasa_frame(assembly)
        _apply_frame(isolated, origin, basis)
        _apply_frame(assembly, origin, basis)
        sr = ShrakeRupley(n_points=240)
        sr.compute(isolated, level="R")
        isolated_sasa = sum(float(getattr(r, "sasa", 0.0)) for r in isolated.get_residues())
        sr.compute(assembly, level="R")
        assembly_chain = assembly[chain.id]
        assembly_sasa = sum(float(getattr(r, "sasa", 0.0)) for r in assembly_chain.get_residues())
        return isolated_sasa, assembly_sasa, "biopython_shrake_rupley_240_canonical_frame"
    except Exception as exc:
        raise InputError(f"SASA calculation failed: {type(exc).__name__}: {exc}") from exc


def _atom_distance(left, right, name_left: str, name_right: str) -> float | None:
    if name_left in left and name_right in right:
        return float(np.linalg.norm(np.asarray(left[name_left].coord, dtype=float)
                                    - np.asarray(right[name_right].coord, dtype=float)))
    return None


def _chain_breaks(chain) -> list[dict[str, Any]]:
    residues = [r for r in chain if _residue_class(r) == "polymer"]
    breaks = []
    for left, right in zip(residues, residues[1:]):
        for atoms, limit in ((("C", "N"), PEPTIDE_BREAK_A), (("O3'", "P"), NUCLEIC_BREAK_A), (("CA", "CA"), CA_BREAK_A)):
            distance = _atom_distance(left, right, *atoms)
            if distance is not None:
                break
        else:
            continue  # no shared backbone atom pair: the link cannot be checked
        if distance <= limit:
            continue
        gap = int(right.id[1]) - int(left.id[1]) - 1
        breaks.append({
            "chain_id": str(chain.id),
            "after": [int(left.id[1]), str(left.id[2]).strip(), str(left.resname)],
            "before": [int(right.id[1]), str(right.id[2]).strip(), str(right.resname)],
            "atoms": "-".join(atoms), "distance_A": round(distance, 3),
            "numbering_gap": gap if gap > 0 else None,
        })
    return breaks


def _declared_unobserved(path: Path, model_number: int) -> tuple[str, list[tuple[str, int, str, str]]]:
    """Unobserved polymer residues the file itself declares, for the selected model."""
    rows: list[tuple[str, int, str, str]] = []
    if path.name.lower().endswith((".cif", ".mmcif")):
        try:
            doc = MMCIF2Dict(str(path))
        except Exception:
            return "unreadable", rows
        prefix = "_pdbx_unobs_or_zero_occ_residues."
        if prefix + "auth_seq_id" not in doc:
            return "not_declared_in_file", rows
        count = len(_as_list(doc[prefix + "auth_seq_id"]))

        def column(name: str, default: str = "") -> list[str]:
            values = _as_list(doc.get(prefix + name))
            return values if len(values) == count else [default] * count

        for chain, seq, icode, name, polymer, occupancy, model in zip(
                column("auth_asym_id"), column("auth_seq_id"), column("PDB_ins_code", "?"),
                column("auth_comp_id"), column("polymer_flag", "Y"), column("occupancy_flag", "1"),
                column("PDB_model_num", str(model_number))):
            if polymer.upper() != "Y" or occupancy != "1" or not seq.lstrip("-").isdigit():
                continue
            if model.isdigit() and int(model) != model_number:
                continue
            rows.append((chain, int(seq), "" if icode in {"?", "."} else icode, name))
        return "mmcif_pdbx_unobs_or_zero_occ_residues", rows
    pattern = re.compile(r"^REMARK 465 +(?:(\d+) +)?([A-Z0-9]{1,3}) +(\S) +(-?\d+)([A-Z]?) *$")
    seen_header = False
    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return "unreadable", rows
    for line in lines:
        if not line.startswith("REMARK 465"):
            continue
        if "RES C SSSEQI" in line:
            seen_header = True
            continue
        match = pattern.match(line.rstrip())
        if seen_header and match:
            model, name, chain, seq, icode = match.groups()
            if model and int(model) != model_number:
                continue
            rows.append((chain, int(seq), icode, name))
    return ("pdb_remark_465" if seen_header else "not_declared_in_file"), rows


def _unresolved_report(path: Path, model, operator_record: Mapping[str, Any], model_number: int,
                       minimum: Mapping[tuple, float]) -> tuple[dict[str, Any], list[str]]:
    interface = {(k[0], k[1], k[2]) for pair in minimum for k in pair}
    breaks = [row for chain in model for row in _chain_breaks(chain)]
    for row in breaks:
        row["at_interface"] = any((row["chain_id"], row[side][0], row[side][1]) in interface for side in ("after", "before"))
    source, declared = _declared_unobserved(path, model_number)
    copies: dict[str, list[str]] = {}
    for row in operator_record.get("chain_copies", []):
        copies.setdefault(str(row["source_chain_id"]), []).append(str(row["copy_chain_id"]))
    resolved = {
        str(chain.id): sorted((int(r.id[1]), str(r.id[2]).strip()) for r in chain if _residue_class(r) == "polymer")
        for chain in model
    }
    stretches = []
    for source_chain in sorted({row[0] for row in declared}):
        listed = sorted((seq, icode) for chain, seq, icode, _name in declared if chain == source_chain)
        groups: list[list[tuple[int, str]]] = []
        for item in listed:
            if groups and item[0] - groups[-1][-1][0] <= 1:
                groups[-1].append(item)
            else:
                groups.append([item])
        for chain_id in copies.get(source_chain, [source_chain]):
            present = resolved.get(chain_id, [])
            for group in groups:
                before = [r for r in present if r < group[0]]
                after = [r for r in present if r > group[-1]]
                flank = ([before[-1]] if before else []) + ([after[0]] if after else [])
                stretches.append({
                    "chain_id": chain_id, "first": list(group[0]), "last": list(group[-1]),
                    "residue_count": len(group),
                    "flanking_resolved": [list(r) for r in flank],
                    "at_interface": any((chain_id, r[0], r[1]) in interface for r in flank),
                })
    at_breaks = sum(1 for row in breaks if row["at_interface"])
    at_declared = sum(1 for row in stretches if row["at_interface"])
    report = {
        "rule": (
            "a chain break is a gap between consecutive polymer residues longer than "
            f"{PEPTIDE_BREAK_A} A (C-N), {NUCLEIC_BREAK_A} A (O3'-P) or {CA_BREAK_A} A (CA-CA); a declared "
            "stretch is a run of unobserved polymer residues the file lists; either is at the interface "
            "when a resolved residue next to it has an interface contact"
        ),
        "chain_breaks": breaks,
        "declared_unobserved": {"source": source, "stretches": stretches},
        "at_interface": {"chain_breaks": at_breaks, "declared_stretches": at_declared},
        "complete_counts_chains_only": True,
        "note": ("'complete' says only whether every expected chain is present; it does not count "
                 "unresolved residues. Unobserved terminal residues are found only when the file "
                 "declares them."),
    }
    warnings = []
    if at_breaks or at_declared:
        warnings.append(
            f"{at_breaks} chain break(s) and {at_declared} declared unobserved stretch(es) sit next to "
            "interface residues; contacts and burial there are lower bounds, and 'complete' does not "
            "count them"
        )
    return report, warnings


def analyze(
    manifest: Mapping[str, Any], isolated_path: str | Path, assembly_path: str | Path, *,
    subject_chain: str, relationship: str, reference_id: str = "", assembly_id: str | None = None,
    expected_chains: Iterable[str] = (), contact_cutoff_A: float = CONTACT_CUTOFF_A,
    sasa_backend: str = "auto", model: int | None = None, atom_scope: str | None = None,
    report_unresolved: bool = False,
) -> dict[str, Any]:
    """Contacts, burial and stoichiometry of one chain in a declared assembly.

    The three keywords after ``sasa_backend`` are opt-in. Left at their defaults the
    result is the same, byte for byte, as before they existed: the first model is
    read (a file with more than one model gains a ``model_selection`` record and a
    warning), every non-hydrogen atom counts as a contact, and no unresolved-residue
    report is made. ``model`` picks a model by the number written in the file;
    ``atom_scope`` names what counts as contact and surface (``ATOM_SCOPES``);
    ``report_unresolved`` adds ``unresolved_residues``. Each choice made is named in
    the output.
    """
    if relationship not in RELATIONSHIPS:
        raise InputError(f"relationship must be one of {sorted(RELATIONSHIPS)}")
    if atom_scope is not None and atom_scope not in ATOM_SCOPES:
        raise InputError(f"atom_scope must be one of {sorted(ATOM_SCOPES)}")
    isolated, assembly = Path(isolated_path), Path(assembly_path)
    if not isolated.is_file() or not assembly.is_file():
        raise InputError("isolated and assembly coordinate files are both required")
    expected_digest = str(manifest.get("coordinate", {}).get("sha256", ""))
    actual_digest = sha256(isolated)
    if not expected_digest or expected_digest != actual_digest:
        raise InputError("StructQC manifest checksum does not match isolated coordinates")
    _isolated_structure, _isolated_model = _load(isolated)
    model_number = model
    _assembly_structure, model, operator_record = _expanded_assembly(assembly, assembly_id, model_number)
    model_selection = operator_record.pop("_model_selection")
    chains = sorted(str(c.id) for c in model)
    resolved_subject_chain = subject_chain
    if resolved_subject_chain not in chains and operator_record["operator_state"] == "applied":
        matching = [
            row["copy_chain_id"] for row in operator_record["chain_copies"]
            if row["source_chain_id"] == subject_chain
        ]
        if matching:
            resolved_subject_chain = sorted(matching)[0]
    if resolved_subject_chain not in chains:
        raise InputError(f"subject chain {subject_chain!r} not found in assembly; available: {chains}")
    metadata = _assembly_metadata(assembly, assembly_id)
    metadata["operator_application"] = operator_record
    subject = model[resolved_subject_chain]
    partners = [c for c in model if str(c.id) != resolved_subject_chain]
    pairs, geometry_method = _contacts(_scoped_atoms(subject, atom_scope),
                                       [a for c in partners for a in _scoped_atoms(c, atom_scope)], contact_cutoff_A)
    minimum: dict[tuple, float] = {}
    for pair in pairs:
        key = (tuple(pair["subject"]), tuple(pair["partner"]))
        minimum[key] = min(minimum.get(key, float("inf")), float(pair["distance_A"]))
    isolated_sasa, assembly_sasa, sasa_method = _sasa(subject, model, sasa_backend, atom_scope)
    expected = sorted(set(str(c) for c in expected_chains))
    observed_identities = set(chains) | {
        row["source_chain_id"] for row in operator_record.get("chain_copies", [])
    }
    complete = None if not expected else set(expected).issubset(observed_identities)
    lower_bound = complete is not True
    residue_contacts: dict[tuple, set[str]] = {}
    for subject_key, partner_key in minimum:
        residue_contacts.setdefault(subject_key, set()).add(str(partner_key[0]))
    document = {
        "schema_version": SCHEMA_VERSION, "module_id": "assembly_context",
        "subject": manifest["subject"],
        "coordinate_sha256": expected_digest, "assembly_sha256": sha256(assembly),
        "input_sha256": {
            "structure_evidence_manifest": _json_sha256(manifest),
            "isolated": expected_digest,
            "assembly": sha256(assembly),
        },
        "reference": {"id": reference_id, "relationship": relationship, "assembly_id": assembly_id},
        "assembly": {
            "file_name": assembly.name, "chains_observed": chains, "chains_expected": expected,
            "complete": complete, "lower_bound": lower_bound, "metadata": metadata,
        },
        "methods": {"contact_geometry": geometry_method, "contact_cutoff_A": contact_cutoff_A, "sasa": sasa_method},
        "config": {
            "subject_chain": subject_chain,
            "resolved_subject_chain": resolved_subject_chain,
            "relationship": relationship,
            "assembly_id": assembly_id,
            "chains_expected": expected,
            "contact_cutoff_A": contact_cutoff_A,
        },
        "surface": {
            "subject_isolated_sasa_A2": round(isolated_sasa, 6),
            "subject_assembly_sasa_A2": round(assembly_sasa, 6),
            "buried_sasa_A2": round(max(0.0, isolated_sasa - assembly_sasa), 6),
        },
        "interfaces": [
            {"subject_chain": key[0][0], "subject_resseq": key[0][1], "subject_icode": key[0][2],
             "subject_resname": key[0][3], "partner_chain": key[1][0], "partner_resseq": key[1][1],
             "partner_icode": key[1][2], "partner_resname": key[1][3], "minimum_distance_A": round(distance, 6)}
            for key, distance in sorted(minimum.items())
        ],
        "residue_contacts": [
            {"chain_id": key[0], "auth_seq_id": key[1], "insertion_code": key[2], "resname": key[3],
             "partner_chains": sorted(partners)}
            for key, partners in sorted(residue_contacts.items())
        ],
        "limitations": [
            "Assembly geometry from one coordinate state is not native surface exposure.",
            "A homolog assembly transfers architecture, not residue identity.",
            "Incomplete assemblies make contacts and burial lower bounds.",
        ],
    }
    # Everything below adds to the document only for a choice the caller made or a
    # multi-model file, so a run without either is unchanged.
    warnings: list[str] = []
    if model_selection["model_count"] > 1 or model_selection["selection"] == "declared":
        metadata["model_selection"] = model_selection
        if model_selection["selection"] != "declared":
            warnings.append(
                f"{assembly.name} holds {model_selection['model_count']} models; only model "
                f"{model_selection['selected_model']} was read. Declare a model to choose another."
            )
    if model_number is not None:
        document["config"]["model"] = model_number
    if atom_scope is not None:
        document["config"]["atom_scope"] = atom_scope
        document["methods"]["atom_scope"] = atom_scope
        document["atom_selection"] = _atom_selection_record(model, atom_scope)
    if report_unresolved:
        document["config"]["report_unresolved"] = True
        report, unresolved_warnings = _unresolved_report(
            assembly, model, operator_record, model_selection["selected_model"], minimum)
        document["unresolved_residues"] = report
        warnings.extend(unresolved_warnings)
    if warnings:
        document["warnings"] = warnings
    return document


def _json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def write_outputs(out_dir: str | Path, document: Mapping[str, Any]) -> list[Path]:
    out = Path(out_dir); out.mkdir(parents=True, exist_ok=True)
    summary, table, layer, run = (out / name for name in (
        "ASSEMBLY_CONTEXT.json", "INTERFACES.tsv", "ASSEMBLY_LAYER.json", "RUN_MANIFEST.json"))
    _json(summary, document)
    fields = ["subject_chain", "subject_resseq", "subject_icode", "subject_resname",
              "partner_chain", "partner_resseq", "partner_icode", "partner_resname", "minimum_distance_A"]
    with table.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader(); writer.writerows(document["interfaces"])
    _json(layer, {
        "schema_version": SCHEMA_VERSION, "contract_id": "structure_layer_bundle",
        "subject": document["subject"], "coordinate_sha256": document["coordinate_sha256"],
        "layer_id": "assembly_interface",
        "records": [
            {"chain_id": r["chain_id"], "auth_seq_id": r["auth_seq_id"], "insertion_code": r["insertion_code"],
             "metric": "assembly_contact", "state": "observed", "value": len(r["partner_chains"]),
             "detail": "contacts partner chain(s) " + ",".join(r["partner_chains"]),
             "source_digest": document["assembly_sha256"],
             "evidence_class": document["reference"]["relationship"]}
            for r in document["residue_contacts"]
        ],
    })
    _json(run, {"schema_version": SCHEMA_VERSION, "module_id": "assembly_context", "version": "0.1.0",
                "input_sha256": document["input_sha256"],
                "parameters": document["config"],
                "runtime_versions": {"python": platform.python_version(), "biopython": Bio.__version__,
                                     "numpy": np.__version__, "scipy": scipy.__version__},
                "optional_runtimes": {
                    "gemmi": "available_not_required" if importlib.util.find_spec("gemmi") else "not_available",
                    "freesasa": (
                        "available_invoked" if str(document["methods"]["sasa"]).startswith("freesasa_")
                        else ("available_not_invoked" if shutil.which("freesasa") else "not_available")
                    ),
                },
                "outputs": [summary.name, table.name, layer.name],
                "missing_evidence": (
                    (["complete_assembly"] if document["assembly"]["lower_bound"] else [])
                    + (["publication_grade_freesasa"] if not str(document["methods"]["sasa"]).startswith("freesasa_") else [])
                )})
    return [summary, table, layer, run]
