from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import platform
from pathlib import Path
import re
import shutil
from typing import Any, Mapping
import xml.etree.ElementTree as ET

import Bio
import numpy as np
from Bio import Align
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

SCHEMA_VERSION = "1.2"
PROVENANCE = {"experimental", "predicted", "unknown"}
AA3 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O",
}
# Explicit sequence normalization only: raw chemical identity remains in every row.
MODIFIED_PARENTS = {"MSE": "MET", "SEP": "SER", "TPO": "THR", "PTR": "TYR", "HYP": "PRO"}
PYROGLUTAMATE = "QE"  # PCA forms from glutamine or glutamate at the start of a chain
BACKBONE = {"N", "CA", "C", "O"}
# Standard DNA/RNA residue names. Read as amino acids they would become "X" and be
# counted as non-standard, so they are kept out of the protein sequence and counted
# per chain instead.
NUCLEIC_ACIDS = {"A", "C", "G", "U", "I", "N", "DA", "DC", "DG", "DT", "DU", "DI", "DN"}

def _sequence_letter(residue):
    name = residue.resname.upper()
    return AA3.get(MODIFIED_PARENTS.get(name, name), "X")

PEPTIDE_BREAK_A = 2.5  # C to N; a peptide bond is about 1.33 A
CRO_BREAK_A = 1.9      # a bond into or out of the chromophore
CA_BREAK_A = 4.2       # CA to CA where C or N is absent; the same limit AssemblyContext uses


def _ports(residue):
    """The atoms where the chain enters and leaves. A chromophore fused from three residues (CRO, CH6, GYS, NRQ and others)
    has no N, CA and C of its own; the chain runs through its N1 and C3."""
    fused = "N1" in residue and "C3" in residue and not all(a in residue for a in ("N", "CA", "C"))
    return ("N1", "C3") if fused else ("N", "C")


def _link(left, right):
    """(is it a break, distance, atom names) between neighbors in a chain. None when no atom pair can decide it."""
    out, into = _ports(left)[1], _ports(right)[0]
    if out in left and into in right:
        distance = float(np.linalg.norm(left[out].coord - right[into].coord))
        limit = CRO_BREAK_A if (out, into) != ("C", "N") else PEPTIDE_BREAK_A
        return distance > limit, distance, (out, into)
    if "CA" in left and "CA" in right:
        distance = float(np.linalg.norm(left["CA"].coord - right["CA"].coord))
        return distance > CA_BREAK_A, distance, ("CA", "CA")
    return None


def _link_residues(chain, selected):
    """The selected residues plus every other residue bonded into the same chain, in file order.

    A residue the sequence map leaves out, such as an oxidized cysteine, still carries the chain. Counting across the
    hole it leaves would report a break that is not there. A free ligand is bonded to nothing here, so it stays out."""
    kept = {id(r) for r in selected}
    inside = list(selected)
    waiting = [r for r in chain if id(r) not in kept and r.id[0].strip() not in ("", "W")
               and (_ports(r) != ("N", "C") or all(a in r for a in ("N", "CA", "C")))]
    grew = True
    while grew and waiting:
        grew = False
        for r in list(waiting):
            into, out = _ports(r)
            limit = CRO_BREAK_A if into == "N1" else 2.0
            if any(("C" in q and np.linalg.norm(q["C"].coord - r[into].coord) <= limit)
                   or ("N" in q and np.linalg.norm(r[out].coord - q["N"].coord) <= limit) for q in inside):
                inside.append(r)
                waiting.remove(r)
                grew = True
    chosen = {id(r) for r in inside}
    return [r for r in chain if id(r) in chosen]


def _coordinate_residues(chain):
    rows = list(chain)
    selected = []
    for residue in rows:
        if residue.id[0] == " ":
            if residue.resname.strip().upper() in NUCLEIC_ACIDS:
                continue
            selected.append(residue)
            continue
        if residue.resname.upper() not in MODIFIED_PARENTS or not {"N", "CA", "C"}.issubset(residue.child_dict):
            continue
        # A free amino-acid ligand must not be silently added to the polymer.
        connected = any(other.id[0] == " " and (
            ("C" in other and np.linalg.norm(other["C"].coord-residue["N"].coord) <= 2.0)
            or ("N" in other and np.linalg.norm(residue["C"].coord-other["N"].coord) <= 2.0))
            for other in rows if other is not residue)
        if connected:
            selected.append(residue)
    return selected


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


def read_json(path: str | Path | None) -> Any:
    if path is None:
        return None
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise InputError(f"cannot read JSON {path}: {exc}") from exc


def _pdb_id(value: Any) -> str | None:
    """A PDB ID in its short form, so ``pdb_00001omp`` and ``1omp`` are both ``1OMP``. None for anything else."""
    text = str(value or "").strip().upper()
    short = re.fullmatch(r"(?:PDB_0000)?([1-9][A-Z0-9]{3})", text)
    return short.group(1) if short else text if re.fullmatch(r"PDB_[A-Z0-9]{8}", text) else None


def _declared_identity(fields: Mapping[str, Any], found: dict[str, set]) -> None:
    """Collect what a report says it describes: an entry, a revision of it, or the exact coordinate bytes."""
    for key in ("pdbid", "pdb_id", "extended_pdbid"):
        if _pdb_id(fields.get(key)):
            found["entry_ids"].add(_pdb_id(fields[key]))
    for key in ("structure_sha256", "coordinate_sha256"):
        if fields.get(key) not in (None, ""):
            found["coordinate_sha256"].add(str(fields[key]).strip().lower())
    revision = tuple(str(fields.get(key) or "").strip() for key in ("PDB-revision-number", "PDB-revision-date"))
    if any(revision):
        found["revisions"].add(revision)


def _coordinate_identity(path: Path) -> tuple[str | None, list[str] | None]:
    """The PDB entry and its latest revision (number, date), as the coordinate file states them."""
    with path.open(encoding="utf-8", errors="replace") as handle:
        lines = handle.read(8000).splitlines()
    first = next((line for line in lines if line.strip() and not line.startswith("#")), "")
    if not first.lower().startswith("data_"):
        entries = {_pdb_id(line[62:66]) for line in lines if line.startswith("HEADER")} - {None}
        return (entries.pop() if len(entries) == 1 else None), None
    document = MMCIF2Dict(str(path))

    def column(name: str) -> list[str]:
        value = document.get(name, [])
        return [value] if isinstance(value, str) else value

    entries = column("_entry.id")
    history = [(int(number), date.strip()) for number, date in zip(
        column("_pdbx_audit_revision_history.ordinal"),
        column("_pdbx_audit_revision_history.revision_date")) if number.isdigit()]
    return (_pdb_id(entries[0]) if len(entries) == 1 else None,
            [str(max(history)[0]), max(history)[1]] if history else None)


def check_report_identity(report: Mapping[str, Any], structure: str | Path) -> tuple[dict[str, Any], list[str]]:
    """Compare a validation report with the structure it was supplied for.

    A report that names another entry, or other coordinate bytes, is refused. Anything less than a
    match is kept and labeled, because many valid reports name nothing. Returns the report and warnings.
    """
    path = Path(structure)
    result = dict(report)
    declared = result.pop("declared_identity", None) or {}
    ids, hashes = set(declared.get("entry_ids", [])), set(declared.get("coordinate_sha256", []))
    revisions = [list(r) for r in declared.get("revisions", [])]
    entry, revision = _coordinate_identity(path)
    if entry and ids and ids != {entry}:
        raise InputError(f"validation report entry mismatch: the structure is {entry}, "
                         f"the report describes {', '.join(sorted(ids))}")
    actual = sha256(path)
    if hashes and hashes != {actual}:
        raise InputError("validation report checksum mismatch: the report was made for a different coordinate file")
    same_entry = bool(entry) and ids == {entry}
    warnings: list[str] = []
    if hashes:
        state, limit = "declared_coordinate_hash_match", (
            "The report declares these exact coordinate bytes. That does not authenticate the validator.")
    elif same_entry and revision is not None and revisions == [revision]:
        state, limit = "entry_and_revision_match", (
            "The report matches by entry and revision, not by exact file; an edited copy keeps the same header.")
    else:
        state = "entry_match_coordinates_unverified" if same_entry else "unverified"
        limit = "Nothing confirms that the report describes these exact coordinates."
        if ids:
            named = ", ".join(sorted(ids)) + (f" revision {revisions[0][0]}" if len(revisions) == 1 and revisions[0][0] else "")
            stated = (entry or "no PDB entry") + (f" revision {revision[0]}" if entry and revision else "")
            warnings.append(f"The validation report describes {named}; the structure file states {stated}. "
                            "The match between them is not confirmed.")
    result["identity"] = {"state": state, "coordinate_entry_id": entry, "report_entry_ids": sorted(ids),
                          "coordinate_revision": revision, "report_revisions": revisions,
                          "coordinate_sha256": actual}
    result["limitations"] = [*report.get("limitations", []), limit]
    return result, warnings


def read_validation_report(path: str | Path | None) -> dict[str, Any] | None:
    """Import a checksum-bound validation summary without reinterpreting its scores."""
    if path is None:
        return None
    source = Path(path)
    if not source.is_file():
        raise InputError(f"validation report not found: {source}")
    raw = source.read_bytes()
    suffix = source.suffix.lower()
    if suffix not in {".json", ".xml"}:
        suffix = ".xml" if raw.lstrip().startswith(b"<") else ".json"
    candidates: dict[str, Any] = {}
    imported_chirality: list[dict[str, Any]] = []
    declared: dict[str, set] = {"entry_ids": set(), "coordinate_sha256": set(), "revisions": set()}
    if suffix == ".json":
        try:
            document = json.loads(raw)
        except json.JSONDecodeError as exc:
            raise InputError(f"validation JSON cannot be parsed: {exc}") from exc

        def walk(value: Any, prefix: str = "") -> None:
            if isinstance(value, Mapping):
                for key, child in value.items():
                    if any(word in str(key).lower() for word in ("chiral", "stereo")):
                        imported_chirality.append({"path": f"{prefix}_{key}" if prefix else str(key), "value": child})
                    walk(child, f"{prefix}_{key}" if prefix else str(key))
            elif isinstance(value, (int, float)) and not isinstance(value, bool):
                candidates[prefix.lower()] = value
        walk(document)
        if isinstance(document, Mapping):
            _declared_identity(document, declared)
    elif suffix == ".xml":
        try:
            root = ET.fromstring(raw)
        except ET.ParseError as exc:
            raise InputError(f"validation XML cannot be parsed: {exc}") from exc
        _declared_identity(root.attrib, declared)
        for element in root.iter():
            tag = element.tag.rsplit("}", 1)[-1].lower()
            if tag == "entry" and element is not root:
                _declared_identity(element.attrib, declared)
            if any(word in tag for word in ("chiral", "stereo")):
                imported_chirality.append({"tag": tag, "attributes": dict(element.attrib), "text": element.text})
            if element.text and element.text.strip():
                try: candidates[tag] = float(element.text.strip())
                except ValueError: pass
            for key, value in element.attrib.items():
                if any(word in key.lower() for word in ("chiral", "stereo")):
                    imported_chirality.append({"tag": tag, "attribute": key, "value": value})
                try: candidates[f"{tag}_{key.lower()}"] = float(value)
                except ValueError: pass
    else:
        raise InputError("validation report must be JSON or XML")
    normalized = {
        re.sub(r"[^a-z0-9]+", "_", key.lower()).strip("_"): value
        for key, value in candidates.items()
    }
    aliases = {
        "clashscore": ("clashscore", "clash_score"),
        "ramachandran_outliers_percent": (
            "percent_rama_outliers", "rama_outlier_percent", "ramachandran_outlier_percent",
        ),
        "rotamer_outliers_percent": ("percent_rota_outliers", "rotamer_outlier_percent"),
        "r_free": ("pdb_rfree", "r_free", "rfree"),
        "resolution_angstrom": ("pdb_resolution", "resolution"),
        "rsrz_outliers_percent": ("percent_rsrz_outliers", "rsrz_outlier_percent"),
    }
    metrics: dict[str, float] = {}
    for metric, needles in aliases.items():
        # Attribute names such as ``absolute-percentile-clashscore`` contain the
        # word clashscore but are not the metric. Prefer an exact suffix and the
        # shortest qualified key (e.g. Entry.clashscore) to avoid importing a
        # percentile in place of the raw value.
        matches = [
            (key, value) for key, value in normalized.items()
            if any(key == needle or key.endswith("_" + needle) for needle in needles)
        ]
        if matches:
            _key, value = min(matches, key=lambda item: (len(item[0]), item[0]))
            metrics[metric] = float(value)
    return {
        "state": "imported", "format": suffix.removeprefix("."),
        "file_name": source.name, "sha256": hashlib.sha256(raw).hexdigest(),
        "metrics": metrics,
        "declared_identity": {key: sorted(values) for key, values in declared.items()},
        "chirality_findings": {"state": "imported" if imported_chirality else "not_reported", "records": imported_chirality,
                               "scope": "Producing validator scope; separate from local CCD checks."},
        "limitations": ["Imported values retain the producing validator's definitions and are not recomputed by StructQC."],
    }


def read_fasta(path: str | Path | None) -> tuple[str | None, str | None]:
    if path is None:
        return None, None
    identifier: str | None = None
    chunks: list[str] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if identifier is not None:
                raise InputError("reference FASTA must contain exactly one sequence")
            header = line[1:].strip()
            parts = header.split("|")
            identifier = parts[1] if len(parts) >= 3 else header.split()[0]
        elif identifier is not None:
            chunks.append(line.strip())
    sequence = "".join(chunks).upper()
    if not identifier or not sequence:
        raise InputError("reference FASTA contains no sequence")
    return identifier, sequence


def _nucleic_acid_residues(chain) -> int:
    return sum(1 for residue in chain if residue.id[0] == " " and residue.resname.strip().upper() in NUCLEIC_ACIDS)


def _parser(path: Path, file_name: str | None = None):
    lower = (file_name or path.name).lower()
    if lower.endswith((".cif", ".mmcif")):
        return MMCIFParser(QUIET=True).get_structure("query", str(path)), "mmcif"
    return PDBParser(QUIET=True).get_structure("query", str(path)), "pdb"


def _gemmi_metadata(path: Path) -> dict[str, Any]:
    if importlib.util.find_spec("gemmi") is None:
        return {"state": "runtime_missing", "backend": "biopython", "residue_identity": {}}
    try:
        import gemmi  # type: ignore
        parsed = gemmi.read_structure(str(path))
        if len(parsed) == 0:
            raise ValueError("Gemmi found no coordinate models")
        identities: dict[tuple[str, int, str], dict[str, Any]] = {}
        polymers: dict[str, str] = {}
        notes: dict[str, dict[str, Any]] = {}
        if path.name.lower().endswith((".cif", ".mmcif")):
            block = gemmi.cif.read_file(str(path)).sole_block()
            columns = {name: list(block.find_values(name)) for name in (
                "_atom_site.auth_asym_id", "_atom_site.auth_seq_id", "_atom_site.pdbx_PDB_ins_code",
                "_atom_site.label_asym_id", "_atom_site.label_seq_id", "_atom_site.label_entity_id",
            )}
            polymers = _polymers(*(list(block.find_values(f"_entity_poly_seq.{name}")) for name in ("entity_id", "num", "mon_id")))
            notes = _file_notes(lambda name: list(block.find_values(name)))
            for entity, number, monomer in zip(*(list(block.find_values(f"_entity_poly_seq.{name}")) for name in ("entity_id", "num", "mon_id"))):
                name = gemmi.cif.as_string(monomer).strip().upper()
                if entity in notes and number.isdigit() and name not in AA3 and name not in MODIFIED_PARENTS:
                    letter = PYROGLUTAMATE if name == "PCA" else gemmi.find_tabulated_residue(name).one_letter_code.strip().upper()
                    if letter and letter != "X":
                        notes[entity].setdefault("parents", {})[int(number)] = letter
            count = max((len(values) for values in columns.values()), default=0)
            for index in range(count):
                def value(name: str) -> str:
                    values = columns[name]; return str(values[index]) if index < len(values) else ""
                try: auth_seq = int(float(value("_atom_site.auth_seq_id")))
                except ValueError: continue
                insertion = value("_atom_site.pdbx_PDB_ins_code").replace("?", "").replace(".", "")
                label_raw = value("_atom_site.label_seq_id")
                try: label_seq: int | None = int(float(label_raw))
                except ValueError: label_seq = None
                key = (value("_atom_site.auth_asym_id"), auth_seq, insertion)
                identities.setdefault(key, {
                    "label_asym_id": value("_atom_site.label_asym_id"),
                    "label_seq_id": label_seq,
                    "entity_id": value("_atom_site.label_entity_id"),
                })
        else:
            notes = _header_notes(path.read_text(encoding="utf-8", errors="replace"))
        return {
            "state": "validated", "backend": "gemmi", "gemmi_version": getattr(gemmi, "__version__", "unknown"),
            "model_count": len(parsed), "residue_identity": identities, "polymers": polymers, "notes": notes,
        }
    except Exception as exc:
        raise InputError(f"Gemmi coordinate validation failed: {type(exc).__name__}: {exc}") from exc


def _assemblies(path: Path, fmt: str) -> list[dict[str, Any]]:
    if fmt != "mmcif":
        return []
    try:
        doc = MMCIF2Dict(str(path))
    except Exception:
        return []
    ids = doc.get("_pdbx_struct_assembly.id", [])
    details = doc.get("_pdbx_struct_assembly.details", [])
    if isinstance(ids, str):
        ids = [ids]
    if isinstance(details, str):
        details = [details]
    return [
        {"assembly_id": str(aid), "detail": str(details[i]) if i < len(details) else ""}
        for i, aid in enumerate(ids)
    ]


def _prediction_hint(path: Path) -> str | None:
    upper = path.read_text(encoding="utf-8", errors="ignore")[:8000].upper()
    for name in ("ALPHAFOLD", "COLABFOLD", "OPENFOLD", "CHAI", "BOLTZ", "ESMFOLD", "ROSETTAFOLD"):
        if name in upper:
            return f"header mentions {name}"
    if path.name.upper().startswith("AF-"):
        return "filename follows the AlphaFold DB convention"
    return None


def _provenance(raw: Mapping[str, Any] | None, structure: Path) -> tuple[dict[str, Any], list[str]]:
    warnings: list[str] = []
    document = dict(raw or {})
    cls = str(document.get("class", "unknown")).strip().lower()
    if cls not in PROVENANCE:
        raise InputError(f"provenance.class must be one of {sorted(PROVENANCE)}")
    if cls == "experimental" and not str(document.get("method", "")).strip():
        raise InputError("experimental provenance requires method")
    hint = _prediction_hint(structure)
    if cls == "unknown" and hint:
        warnings.append(f"prediction hint observed but not promoted to declared provenance: {hint}")
    if cls == "experimental" and hint:
        warnings.append(f"declared experimental provenance conflicts with prediction hint: {hint}")
    return {
        "class": cls,
        "method": str(document.get("method", "")),
        "source_id": str(document.get("source_id", "")),
        "confidence_encoding": str(document.get("confidence_encoding", "")),
        **({"resolution_angstrom": float(document["resolution_angstrom"])}
           if document.get("resolution_angstrom") not in (None, "") else {}),
    }, warnings


def _sequence_map(observed: str, reference: str | None) -> tuple[dict[int, int], dict[str, Any]]:
    if reference is None:
        return {}, {"state": "unevaluated", "detail": "no reference sequence supplied"}
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(reference, observed)[0]
    mapping: dict[int, int] = {}
    for (rs, re), (os, oe) in zip(alignment.aligned[0], alignment.aligned[1]):
        for offset in range(min(re - rs, oe - os)):
            mapping[int(os + offset)] = int(rs + offset + 1)
    return mapping, _summary(mapping, observed, reference)
ISLAND = 6  # a stretch this short, alone inside a gap, may stand there by chance


EVEN_DIP = 3  # how many equal letters fewer a moving gap may pass through on its way to an equally good place


LABEL_AGREEMENT = 0.8  # the file's labels are used when at least this share of the letters agrees


def _summary(mapping: Mapping[int, int], observed: str, reference: str) -> dict[str, Any]:
    identity = sum(
        1 for oi, ri in mapping.items() if oi < len(observed) and reference[ri - 1] == observed[oi]
    )
    return {
        "state": "evaluated",
        "reference_length": len(reference),
        "coordinate_residues": len(observed),
        "mapped_residues": len(mapping),
        "identity_fraction": round(identity / len(mapping), 6) if mapping else 0.0,
        "coverage_fraction": round(len(set(mapping.values())) / len(reference), 6),
    }


def _slides(mapping: Mapping[int, int], letters: str, reference: str, joined: list[bool] | None = None) -> dict[int, list[int | None]]:
    """Residues of one continuous stretch that fit equally well on the other side of a missing or extra part.

    Returns {index: other positions}. None in the list means "or no reference position at all"."""
    out: dict[int, list[int | None]] = {}
    ordered = sorted(mapping)
    for i, j in zip(ordered, ordered[1:]):
        p, q = mapping[i], mapping[j]
        if joined is not None and not all(joined[i:j]):
            continue
        if j == i + 1 and q > p + 1:            # the reference has residues this stretch lacks
            k = 0
            while j + k < len(letters) and mapping.get(j + k) == q + k and letters[j + k] == reference[q + k - 1] == reference[p + k]:
                out.setdefault(j + k, []).append(p + 1 + k); k += 1
            k = 0
            while i - k >= 0 and mapping.get(i - k) == p - k and letters[i - k] == reference[p - k - 1] == reference[q - 2 - k]:
                out.setdefault(i - k, []).append(q - 1 - k); k += 1
        elif j > i + 1 and q == p + 1:          # this stretch has residues the reference lacks
            for k in range(min(j - i - 1, len(letters) - j)):
                if mapping.get(j + k) != q + k or not letters[i + 1 + k] == letters[j + k] == reference[q + k - 1]:
                    break
                out.setdefault(j + k, []).append(None); out.setdefault(i + 1 + k, []).append(q + k)
            for k in range(min(j - i - 1, i + 1)):
                if mapping.get(i - k) != p - k or not letters[j - 1 - k] == letters[i - k] == reference[p - k - 1]:
                    break
                out.setdefault(i - k, []).append(None); out.setdefault(j - 1 - k, []).append(p - k)
    for found in (_even_gaps(mapping, letters, reference, joined), _islands(mapping, letters, reference, joined)):
        for n, others in found.items():
            out.setdefault(n, []).extend(o for o in others if o not in out.get(n, []))
    return out


def _islands(mapping: Mapping[int, int], letters: str, reference: str, joined: list[bool] | None = None) -> dict[int, list[int | None]]:
    """One to six residues standing alone inside a gap of the reference. A few changed residues beside a missing part find a letter
    or two there by chance, so the place directly after the left neighbor is offered too, and from there every equally good one."""
    lines: list[list[int]] = []
    for i in sorted(mapping):
        if lines and i == lines[-1][-1] + 1 and mapping[i] == mapping[i - 1] + 1:
            lines[-1].append(i)
        else:
            lines.append([i])
    solid = [line for line in lines if len(line) > ISLAND]
    out: dict[int, list[int | None]] = {}
    for left, right in zip(solid, solid[1:]):
        i, j = left[-1], right[0]
        p, q, n = mapping[i], mapping[j], j - i - 1
        if not 0 < n <= ISLAND or q - p - 1 <= n or "*" in letters[i + 1:j] or (joined is not None and not all(joined[i:j])):
            continue
        beside = {i + 1 + k: p + 1 + k for k in range(n)}
        other = {**{r: at for r, at in mapping.items() if not i < r < j}, **beside}
        for r, places in (*((r, [at]) for r, at in beside.items()), *_even_gaps(other, letters, reference, joined).items()):
            out.setdefault(r, []).extend(places)
    return {r: list(dict.fromkeys(o for o in others if o != mapping.get(r))) for r, others in out.items() if any(o != mapping.get(r) for o in others)}


def _even_gaps(mapping: Mapping[int, int], letters: str, reference: str, joined: list[bool] | None = None) -> dict[int, list[int | None]]:
    """The same question where letters differ: a gap that can stand in two places with the same number of equal letters.

    The residues between the two places have both. An alignment shows one of them, and nothing in the letters prefers it."""
    out: dict[int, list[int | None]] = {}
    fits = lambda i, p: 0 < p <= len(reference) and letters[i] == reference[p - 1]
    ordered = sorted(mapping)
    for i, j in zip(ordered, ordered[1:]):
        p, q = mapping[i], mapping[j]
        if "*" in letters[i + 1:j] or (joined is not None and not all(joined[i:j])):
            continue
        for step, a, b, pa, pb in ((1, i, j, p, q), (-1, j, i, q, p)):       # residues from b on move toward a, then the mirror image
            if j == i + 1 and q > p + 1:                 # the reference has residues this stretch lacks
                even = 0
                moved: list[tuple[int, int | None]] = []
                while even > -EVEN_DIP and mapping.get(b + step * len(moved)) == pb + step * len(moved):
                    r, new = b + step * len(moved), pa + step * (len(moved) + 1)
                    even += fits(r, new) - fits(r, mapping[r]); moved.append((r, new))
                    if even == 0:
                        for r, new in moved:
                            out.setdefault(r, []).append(new)
            elif j > i + 1 and q == p + 1:               # this stretch has residues the reference lacks
                even, n = 0, 0
                while even > -EVEN_DIP and mapping.get(b + step * n) == pb + step * n:
                    even += fits(a + step * (n + 1), pb + step * n) - fits(b + step * n, pb + step * n); n += 1
                    if even == 0:
                        for k in range(n):
                            out.setdefault(a + step * (k + 1), []).append(pb + step * k)
                        for k in range(max(0, n - (j - i - 1)), n):
                            out.setdefault(b + step * k, []).append(None)
    return {r: list(dict.fromkeys(o for o in others if o != mapping.get(r))) for r, others in out.items()}


def _fit_scores(letters: str, reference: str) -> np.ndarray:
    """Equal letters for every place the stretch could start."""
    ref = np.frombuffer(reference.encode("latin-1", "replace"), dtype=np.uint8)
    seen = np.frombuffer(letters.encode("latin-1", "replace"), dtype=np.uint8)
    return np.array([int((ref[s:s + len(seen)] == seen).sum()) for s in range(len(ref) - len(seen) + 1)], dtype=int)


def _place_runs(observed: str, reference: str, joined: list[bool], mapping: dict[int, int], whole: bool = True) -> tuple[dict[int, int], dict[int, list[int | None]]]:
    """Without position labels: bonded residues stay side by side, and every equally good order-keeping placement is found.

    When the best placement itself has differing letters, a place that fits only that many letters less well is listed too:
    the construct is known to differ from the reference, and so small a lead does not decide between near-identical repeats.
    A bonded stretch is moved as a whole only where most of its letters agree; a tag would otherwise drag it to a chance fit.
    With ``whole`` false only the aligned blocks are placed, which can never match fewer letters than the alignment."""
    units: list[tuple[int, int, np.ndarray]] = []
    start = 0
    for end in range(len(observed)):
        if end + 1 < len(observed) and joined[end]:
            continue
        run = range(start, end + 1)
        now = sum(i in mapping and reference[mapping[i] - 1] == observed[i] for i in run)
        scores = _fit_scores(observed[start:end + 1], reference) if len(run) <= len(reference) else np.array([], dtype=int)
        if whole and now and len(scores) and scores.max() >= max(now, LABEL_AGREEMENT * len(run)):
            units.append((start, end, scores))
        else:                                     # a tag, or a part this construct lacks: keep the aligned blocks
            a = None
            for i in run:
                if i in mapping and a is None:
                    a = i
                if a is not None and (i + 1 not in mapping or i == end or mapping[i + 1] != mapping[i] + 1):
                    units.append((a, i, _fit_scores(observed[a:i + 1], reference))); a = None
        start = end + 1
    if not units:
        return mapping, {}
    size, low = len(reference), -10 ** 9
    ahead, best = [], np.zeros(size + 1, dtype=int)          # best[x]: everything so far, ending at or before x
    for a, b, scores in units:
        m = b - a + 1
        total = np.full(size + 1, low)
        total[m:] = scores + best[:size + 1 - m]
        ahead.append(total); best = np.maximum.accumulate(total)
    top = int(best[-1])
    if top < 0:
        return mapping, {}
    after, reach = np.zeros(size + 1, dtype=int), []
    for (a, b, scores), total in zip(reversed(units), reversed(ahead)):
        m = b - a + 1                                          # after[x]: the best of all later stretches starting at or after x
        reach.append((total + after)[m:])                      # by start: the best total with this stretch placed there
        here = np.full(size + 1, low); here[:size + 1 - m] = scores + after[m:]
        after = np.maximum.accumulate(here[::-1])[::-1]
    reach.reverse()
    new: dict[int, int] = {}
    undecided: dict[int, list[int | None]] = {}
    floor, left = 0, top
    for n, ((a, b, scores), totals) in enumerate(zip(units, reach)):
        m = b - a + 1
        allowed = [int(s) for s in np.flatnonzero(totals == top) if s >= floor and _rest_fits(units, n, int(s), left, size)]
        was = mapping[a] - 1 if a in mapping and all(mapping.get(i) == mapping[a] + i - a for i in range(a, b + 1)) else None
        pick = was if was in allowed else allowed[0] if was is None else min(allowed, key=lambda s: abs(s - was))
        left -= int(scores[pick]); floor = pick + m
        near = [int(s) for s in np.flatnonzero(totals >= top - (m - int(scores[pick]))) if s != pick]
        if was is not None and pick != was and was not in near:
            near = sorted([*near, was])                        # never leave the aligned place without saying so
        for i in range(a, b + 1):
            new[i] = pick + 1 + i - a
            if near:
                undecided[i] = [s + 1 + i - a for s in near]
    return new, undecided


def _rest_fits(units: list, n: int, start: int, left: int, size: int) -> bool:
    """Can the stretches after this one still reach the best total?"""
    after = np.zeros(size + 1, dtype=int)
    for a, b, scores in reversed(units[n + 1:]):
        m = b - a + 1
        here = np.full(size + 1, -10 ** 9); here[:size + 1 - m] = scores + after[m:]
        after = np.maximum.accumulate(here[::-1])[::-1]
    a, b, scores = units[n]
    return int(scores[start]) + int(after[start + b - a + 1]) == left


# What a file may call a residue that was added in the laboratory. Such a residue is not part of the natural sequence.
ADDED = ("expression tag", "his tag", "linker", "cloning artifact", "initiating methionine", "leader sequence", "insertion")
CLEAR_MATCH = (20, 12, 8)  # of 20 residues in a row 12 have the reference's letters, side by side; a shorter stretch needs 60% and at least 8
CLEARLY_BETTER = 0.15  # one part of a fusion fits the reference better than another when its share of equal letters is this much higher
END_PIECE = 3  # this many residues or fewer, next to an added one, may have found their letters elsewhere by chance
SAME_PROTEIN = 0.8  # the reference is this protein, and not only a relative, when at least this share of the clearly placed letters agrees
KNOWN_LETTERS = frozenset("ACDEFGHIKLMNPQRSTVWYUO")
WHOLE_MATCH = 4  # an added stretch this long that matches letter by letter is taken to be in the reference after all


def _file_notes(rows: Any) -> dict[str, dict[str, Any]]:
    """What a mmCIF file says about its own sequence: {entity: {"notes": {label position: words}, "parts": [(entry, first, last)]}}.

    ``rows`` returns one column as a list. ``parts`` are the stretches the file links to a sequence database;
    ``unread`` is there when such a link could not be read, so that the list may be incomplete."""
    clean = lambda v: str(v).strip().strip("'\"").strip()
    column = lambda *names: zip(*([clean(v) for v in rows(n)] for n in names))
    linked, entity_of, lost = {}, {}, set()
    out: dict[str, dict[str, Any]] = {}
    for ref, db, name, entity in column("_struct_ref.id", "_struct_ref.db_name", "_struct_ref.pdbx_db_accession", "_struct_ref.entity_id"):
        linked[ref] = (f"{'UniProt' if db.upper() == 'UNP' else db} {name}", entity)
    for align, ref, first, last in column("_struct_ref_seq.align_id", "_struct_ref_seq.ref_id", "_struct_ref_seq.seq_align_beg", "_struct_ref_seq.seq_align_end"):
        if ref not in linked:
            lost.add(None)
            continue
        name, entity = linked[ref]
        entity_of[align] = entity
        if not (first.isdigit() and last.isdigit()):
            lost.add(entity)
        else:
            part = (name, int(first), int(last))
            found = out.setdefault(entity, {"notes": {}, "parts": []})
            if part not in found["parts"]:
                found["parts"].append(part)
    noted = list(column("_struct_ref_seq_dif.align_id", "_struct_ref_seq_dif.seq_num", "_struct_ref_seq_dif.details"))
    strands = [clean(v) for v in rows("_struct_ref_seq_dif.pdbx_pdb_strand_id")]
    of_strand = {s.strip(): e for e, all_ in column("_entity_poly.entity_id", "_entity_poly.pdbx_strand_id") for s in all_.split(",")}
    for (align, number, words), strand in zip(noted, strands if len(strands) == len(noted) else [""] * len(noted)):
        entity = entity_of.get(align) or of_strand.get(strand)
        if align not in entity_of:                   # the note outlived its link; the chain still says whose it is
            lost.add(entity)
        if entity and number.isdigit() and words.lower() in ADDED:
            out.setdefault(entity, {"notes": {}, "parts": []})["notes"][int(number)] = words.lower()
    lost.update(e for _, e in linked.values() if e not in entity_of.values())      # named as linked, but without the link itself
    if None in lost:                                 # it does not even say which protein the link belongs to
        lost.update(e for e, in column("_entity_poly.entity_id"))
    for entity in lost - {None}:
        out.setdefault(entity, {"notes": {}, "parts": []})["unread"] = True
    return out


def _header_notes(text: str) -> dict[str, dict[str, Any]]:
    """The same from the SEQADV and DBREF lines of a PDB file, by chain and author number: {chain: {"notes": {(number, code): words}, "parts": [...]}}.

    A link with a long accession takes two lines: DBREF1 has the residues, DBREF2 the accession."""
    out: dict[str, dict[str, Any]] = {}
    chain = lambda line: out.setdefault(line[12], {"notes": {}, "parts": []})
    source = lambda line: "UniProt" if line[26:32].strip() == "UNP" else line[26:32].strip()
    half: dict[str, int] = {}                    # chain: the DBREF1 part that still waits for its accession
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM", "MODEL")):
            break
        try:
            if line.startswith("SEQADV") and line[49:70].strip().lower() in ADDED:
                out.setdefault(line[16], {"notes": {}, "parts": []})["notes"][int(line[18:22]), line[22].strip()] = line[49:70].strip().lower()
            elif line.startswith(("DBREF ", "DBREF1")):
                long = line[5] == "1"
                chain(line)["parts"].append((f"{source(line)} {(line[47:67] if long else line[33:41]).strip()}", int(line[14:18]), int(line[20:24])))
                if long:
                    half[line[12]] = len(out[line[12]]["parts"]) - 1
            elif line.startswith("DBREF2") and line[12] in half and line[18:40].strip():
                parts, n = out[line[12]]["parts"], half.pop(line[12])
                parts[n] = (f"{parts[n][0].split()[0]} {line[18:40].strip()}", *parts[n][1:])
        except (ValueError, IndexError):
            if line.startswith("DBREF") and len(line) > 12:
                chain(line)["unread"] = True
    for found in out.values():
        if not found["parts"]:                   # each SEQADV line belongs to a link, and there is none
            found["unread"] = True
    return out


def _clear_stretches(some: list[int], letters: str, reference: str) -> list[list[int]]:
    """The unbroken stretches of ``some`` that the reference clearly contains, each placed on its own.

    Only letters at one distance from the reference count: a short tag can match letter by letter when it is scattered."""
    width, need, least = CLEAR_MATCH
    runs: list[list[int]] = []
    for i in some:
        if runs and i == runs[-1][-1] + 1:
            runs[-1].append(i)
        else:
            runs.append([i])
    found = []
    for run in runs:
        n = min(width, len(run))
        if n < least:
            continue
        text = "".join(letters[i] for i in run)
        alone = _sequence_map(text, reference)[0]
        apart = [alone[k] - k if k in alone and reference[alone[k] - 1] == x else None for k, x in enumerate(text)]
        if any(piece.count(d) >= (need if n == width else max(least, -(-6 * n // 10)))
               for piece in (apart[a:a + n] for a in range(len(run) - n + 1)) for d in set(piece) - {None}):
            found.append(run)
    return found


def _stands_in(some: list[int], numbers: list[int | None], letters: str, reference: str, places: Mapping[int, int]) -> bool | None:
    """Does the reference contain this part in one line? Each piece without a missing residue is judged on its own.
    None: every piece is too short to tell."""
    pieces: list[list[int]] = []
    for i in some:
        if pieces and i == pieces[-1][-1] + 1 and numbers[i] == (numbers[i - 1] or 0) + 1:
            pieces[-1].append(i)
        else:
            pieces.append([i])
    long = [piece for piece in pieces if len(piece) >= CLEAR_MATCH[2]]
    if long:
        return any(_clear_stretches(piece, letters, reference) for piece in long)
    if len(pieces) != 1:
        return None
    piece = pieces[0]                                    # under 8 residues: all in one line, most letters equal
    return all(i in places for i in piece) and len({places[i] - i for i in piece}) == 1 \
        and 10 * sum(letters[i] == reference[places[i] - 1] for i in piece) >= 6 * len(piece)


def _outdone(groups: Mapping[Any, list[int]], letters: str, reference: str) -> set[Any]:
    """Of several parts that want the same place in the reference, those that fit it clearly worse than another one."""
    if len(groups) < 2:
        return set()
    fit = {}
    for name, idx in groups.items():
        text = "".join(letters[i] for i in idx)
        alone = _sequence_map(text, reference)[0] if text else {}
        fit[name] = (sum(reference[p - 1] == text[k] for k, p in alone.items()) / max(1, len(text)), set(alone.values()))
    sure = {name for name, idx in groups.items() if _clear_stretches(idx, letters, reference)}
    return {a for a, (s, at) in fit.items() for b in sure - {a} if fit[b][0] >= s + CLEARLY_BETTER
            and 2 * len(at & fit[b][1]) > len(at)}


def _outside_reference(letters: str, reference: str, plain: Mapping[int, int], told: Mapping[str, Any] | None, numbers: list[Any]) -> tuple[dict[int, str], set[int]]:
    """Residues that do not belong to the reference, with the file's words for them. ``numbers`` names each letter the way ``told`` does.
    The second value holds the residues the file says nothing about, when its links are unreadable or do not cover the whole protein.

    A reference that is exactly this construct contains the added residues too, so then nothing is left out. A residue
    without a link to a database counts as added only where the links are complete. They are not when one could not be
    read, or when a stretch without a link clearly matches the reference: then the letters decide, as without notes."""
    if not told or reference == letters:
        return {}, set()
    place = [n[0] if isinstance(n, tuple) else n for n in numbers]
    spans = [(name, [i for i, n in enumerate(place) if n is not None and first <= n <= last]) for name, first, last in told["parts"]]
    same = lambda idx: sum(i in plain and reference[plain[i] - 1] == letters[i] for i in idx) / len(idx) if idx else 0.0
    inside = {i for _, idx in spans for i in idx}
    loose = [i for i, n in enumerate(numbers) if i not in inside and n not in told["notes"] and place[i] is not None] if inside else []
    clear = _clear_stretches(loose, letters, reference)
    groups: dict[Any, list[int]] = {name: sorted({i for other, idx in spans if other == name for i in idx}) for name, _ in spans}
    groups.update({n: run for n, run in enumerate(clear)})
    worse = _outdone(groups, letters, reference)
    if worse:                                            # the others are judged without them
        gone = {i for name in worse for i in groups[name]}
        plain = _sequence_map("".join("*" if i in gone else x for i, x in enumerate(letters)), reference)[0]
        clear = [run for n, run in enumerate(clear) if n not in worse]
    share: dict[str, float] = {name: max(same(idx) for other, idx in spans if other == name) for name, _ in spans}
    best = max([*share.values(), *(same(run) for run in clear)], default=0.0)
    foreign = {name for name, s in share.items() if name in worse or (best >= 0.5 and s < best / 2)}
    fits = {name: _stands_in(groups[name], place, letters, reference, plain) for name in share}
    if clear or True in fits.values():                   # scattered letters of a partner can add up to a high share in a long reference
        foreign |= {name for name, there in fits.items() if there is False}
    why: dict[int, str] = {}
    unlinked = {i for name in worse if isinstance(name, int) for i in groups[name]} if told.get("unread") or clear else set(loose)
    for i, n in enumerate(numbers):
        if n in told["notes"]:
            why[i] = told["notes"][n]
        elif i in unlinked:
            why[i] = "not linked to a sequence database"
    for name, idx in spans:
        if name in foreign:
            why.update({i: f"part of another protein, {name}" for i in idx if not any(i in other for n, other in spans if n not in foreign)})
    # With complete links nothing is left here: a residue is linked, or it is counted as added.
    silent = {i for i, n in enumerate(numbers) if i not in inside and i not in why and n not in told["notes"] and place[i] is not None}
    return why if len(why) < len(letters) else {}, silent


def _mark_unlinked(places: Mapping[int, int], undecided: dict[int, list[int | None]], letters: str, reference: str, silent: set[int],
                   joined: list[bool] | None = None) -> None:
    """The file is silent about these residues, so letters alone place them. Sure is only one that stands in line with a clear match;
    any other may be a tag that found its letters by chance: it keeps its place, marked "or none"."""
    width, need, least = CLEAR_MATCH
    sure: set[int] = set()
    line: list[int] = []
    for i in [*sorted(places), None]:
        if line and (i is None or i != line[-1] + 1 or places[i] != places[line[-1]] + 1 or (joined is not None and not joined[line[-1]])):
            same = [letters[k] == reference[places[k] - 1] for k in line]
            n = min(width, len(line))
            if silent & set(line) and n >= least and any(sum(same[a:a + n]) >= (need if n == width else max(least, -(-6 * n // 10))) for a in range(len(line) - n + 1)):
                top = total = first = 0
                best = (0, 0)                                # the stretch with the most equal letters, less the differing ones
                for k, equal in enumerate(same):
                    if total <= 0:
                        total, first = 0, k
                    total += 1 if equal else -1
                    if total > top:
                        top, best = total, (first, k + 1)
                sure.update(line[best[0]:best[1]])
            line = []
        if i is not None:
            line.append(i)
    for i in silent - sure:
        if i in places and None not in undecided.get(i, []):
            undecided[i] = [*undecided.get(i, []), None]


def _same_letter_beside(places: dict[int, int], letters: str, reference: str, out: Mapping[int, str], joined: list[bool] | None = None,
                        parents: Mapping[int, str] | None = None) -> dict[int, list[int | None]]:
    """An added residue next to the protein can have the very letter the reference has there. Nothing can tell the two apart:
    it keeps that place, marked "or none"; a longer match counts as part of the reference. ``parents`` has the letters of modified residues."""
    marked: dict[int, list[int | None]] = {}
    taken = set(places.values())
    for start in sorted(places):
        for step in (-1, 1):
            i, p, walk = start + step, places[start] + step, []
            while i in out and i not in places and 0 < p <= len(reference) and p not in taken and reference[p - 1] in (letters[i], *(parents or {}).get(i, "")) \
                    and (joined is None or joined[min(i, i - step)]):
                walk.append((i, p)); i += step; p += step
            for i, p in walk:
                places[i] = p; taken.add(p)
                if len(walk) < WHOLE_MATCH:
                    marked[i] = [None]
    return marked


def _carry_on(places: dict[int, int], undecided: dict[int, list[int | None]], size: int) -> None:
    """A whole sequence whose last few residues fit both directly after the rest and far away: show the direct place first.

    The other place would need a part cut out of the protein, and it stays listed. The same holds for the first residues."""
    for order, step in ((sorted(places, reverse=True), 1), (sorted(places), -1)):
        end = []
        for i in order:
            if i not in undecided or (end and i != end[-1] - step):
                break
            end.append(i)
        for n in range(len(end), 0, -1):                 # the longest end piece that can move as a whole
            piece = end[:n]; beside = places.get(piece[-1] - step)
            if beside is None or abs(places[piece[-1]] - beside) == 1:
                continue
            new = {i: beside + step * (abs(i - piece[-1]) + 1) for i in piece}
            if all(p in undecided[i] and 0 < p <= size for i, p in new.items()):
                for i, p in new.items():
                    undecided[i] = sorted([q for q in undecided[i] if q != p] + [places[i]], key=lambda x: (x is None, x or 0)); places[i] = p
                break


def _hold_ends(places: dict[int, int], undecided: dict[int, list[int | None]], out: Mapping[int, str], size: int, joined: list[bool] | None = None) -> None:
    """One to three residues between an added one and the rest of the protein, placed away from that rest: show the place directly
    beside it first. A changed residue there finds its letter somewhere else by chance. The other place stays listed.
    One that found no place at all gets the direct one too, marked "or none"."""
    taken = set(places.values())
    for start in sorted(places):
        for step in (1, -1):                                 # step leads from the protein to the added residue
            walk = []
            while start + step * (len(walk) + 1) not in places and start + step * (len(walk) + 1) not in out and len(walk) <= END_PIECE:
                walk.append(start + step * (len(walk) + 1))
            new = {i: places[start] + i - start for i in walk}
            if 0 < len(walk) <= END_PIECE and start + step * (len(walk) + 1) in out and all(0 < p <= size and p not in taken for p in new.values()) \
                    and all(joined is None or joined[min(i, i - step)] for i in walk):
                places.update(new); taken.update(new.values()); undecided.update({i: [None] for i in walk})
    for start in sorted(places):
        for step in (1, -1):                                 # step leads from the added residue into the protein
            if start - step not in out or start - step in places:
                continue
            piece = [start]
            while piece[-1] + step in places and places[piece[-1] + step] == places[piece[-1]] + step and len(piece) <= END_PIECE:
                piece.append(piece[-1] + step)
            rest = piece[-1] + step
            if len(piece) > END_PIECE or rest not in places or (places[rest] - places[piece[-1]]) * step <= 1 \
                    or not all(joined is None or joined[min(i, i + step)] for i in piece):
                continue
            new = {i: places[rest] - (rest - i) for i in piece}
            if all(0 < p <= size and (p not in taken) for p in new.values()):
                for i, p in new.items():
                    undecided[i] = sorted({*(q for q in undecided.get(i, []) if q != p), places[i]}, key=lambda x: (x is None, x or 0))
                    taken.discard(places[i]); taken.add(p); places[i] = p


def _cut_off(places: dict[int, int], undecided: dict[int, list[int | None]], out: Mapping[int, str], letters: str, reference: str) -> None:
    """One to three residues with added ones, or the end of the chain, on both sides. They may be the last of the protein, or as much an
    addition as their neighbors: they are shown directly beside the protein, marked "or none"."""
    own = [i for i in range(len(letters)) if i not in out]
    runs: list[list[int]] = []
    for i in own:
        if runs and i == runs[-1][-1] + 1:
            runs[-1].append(i)
        else:
            runs.append([i])
    small = [run for run in runs if len(run) <= END_PIECE and len(run) < len(own)]
    for run in small:
        rest = [i for i in places if i not in {k for r in small for k in r}]
        after, before = min((i for i in rest if i > run[-1]), default=None), max((i for i in rest if i < run[0]), default=None)
        here = [places.get(i) for i in run]
        if None in here or any(b != a + 1 for a, b in zip(here, here[1:])) or any(letters[i] != reference[p - 1] for i, p in zip(run, here)):
            taken = {p for i, p in places.items() if i not in run}
            beside = [[places[after] - len(run) + k for k in range(len(run))]] if after is not None else []
            beside += [[places[before] + 1 + k for k in range(len(run))]] if before is not None else []
            here = next((new for new in beside if all(0 < p <= len(reference) and p not in taken for p in new)), [])
            # An earlier place whose letter fits stays listed, and stays shown when there is no room beside the protein (review of 2026-12-21).
            kept = {i: [p for p in [places.get(i), *undecided.get(i, [])] if p is not None and letters[i] == reference[p - 1]] for i in run}
            if not here:
                for i in run:
                    if kept[i]:
                        places[i] = kept[i][0]
                    else:
                        places.pop(i, None); undecided.pop(i, None)
            else:
                for i, p in zip(run, here):
                    places[i] = p; undecided[i] = [q for q in dict.fromkeys(kept[i]) if q != p]
                    if not undecided[i]:
                        del undecided[i]
        for i in run:
            if i in places and None not in undecided.get(i, []):
                undecided[i] = [*undecided.get(i, []), None]


def _linked(told: Mapping[str, Any] | None, numbers: list[Any]) -> set[int]:
    """Residues the file links to a natural sequence. A link to the entry itself ("PDB ...") says nothing about nature."""
    spans = [(first, last) for name, first, last in (told or {}).get("parts", ()) if not name.startswith("PDB ")]
    place = [n[0] if isinstance(n, tuple) else n for n in numbers]
    return {i for i, n in enumerate(place) if n is not None and any(first <= n <= last for first, last in spans)}


def _lines(places: Mapping[int, int], joined: list[bool] | None = None) -> list[list[int]]:
    """The placed residues, cut wherever the chain or the reference skips one. ``joined`` (seen residues only) also cuts at a break in the chain."""
    lines: list[list[int]] = []
    for i in sorted(places):
        if lines and i == lines[-1][-1] + 1 and places[i] == places[i - 1] + 1 and (joined is None or joined[i - 1]):
            lines[-1].append(i)
        else:
            lines.append([i])
    return lines


def _unlike(line: list[int], places: Mapping[int, int], letters: str, reference: str) -> int:
    """How many residues at the start of ``line`` look like a tag: at most one in four of the known letters is equal, and then the protein begins.

    An unknown letter on either side is neither equal nor different."""
    least = CLEAR_MATCH[2]
    pairs = [(letters[i], reference[places[i] - 1]) for i in line]
    known, fits = [a in KNOWN_LETTERS and b in KNOWN_LETTERS for a, b in pairs], [a == b for a, b in pairs]
    body = next((k for k in range(len(line) - least + 1) if fits[k] and 2 * sum(fits[k:k + least]) >= least), 0)
    return max((k + 1 for k in range(body) if known[k] and not fits[k] and 4 * sum(fits[:k + 1]) <= sum(known[:k + 1])), default=0)


def _sure_lines(places: Mapping[int, int], letters: str, reference: str, joined: list[bool] | None = None) -> list[list[int]]:
    """The stretches that clearly are the protein: at least four equal letters with at most one different, or 60% of a longer one.

    None at all when they differ from the reference as a mere relative does; then a differing end means nothing either.
    An end that looks like a tag is left out of the count, or a long tag would make its own protein look like a relative."""
    equal = lambda line: sum(letters[i] == reference[places[i] - 1] for i in line)
    def body(line: list[int]) -> list[int]:
        head, tail = _unlike(line, places, letters, reference), _unlike(line[::-1], places, letters, reference)
        return line[head:len(line) - tail]
    lines = _lines(places, joined)
    bodies = {line[0]: body(line) for line in lines}
    sure = [line for line in lines if equal(b := bodies[line[0]]) >= WHOLE_MATCH and (len(b) - equal(b) <= 1 or len(b) > ISLAND and 10 * equal(b) >= 6 * len(b))]
    if sum(map(len, sure)) < CLEAR_MATCH[0]:
        return []
    span = [i for i in places if bodies[sure[0][0]][0] <= i <= bodies[sure[-1][0]][-1]]            # with the poorer stretches between them
    return sure if equal(span) >= SAME_PROTEIN * len(span) else []


def _beside(piece: list[int], start: int, step: int, letters: str, reference: str) -> dict[int, int]:
    """Places for ``piece`` directly beside position ``start``, going outward by ``step``; one gap where it clearly helps (scores as in _sequence_map)."""
    fit = lambda new: sum(2 if letters[i] == reference[p - 1] else -1 for i, p in new.items())
    inside = lambda new: {i: p for i, p in new.items() if 0 < p <= len(reference)}
    best = inside({i: start + step * (k + 1) for k, i in enumerate(piece)}); top = plain = fit(best)
    for gap in (1, 2, 3):
        for cut in range(len(piece)):
            for new in ({i: start + step * (k + 1 + (gap if k >= cut else 0)) for k, i in enumerate(piece)},       # the reference has more
                        {i: start + step * (k + 1 - (gap if k >= cut else 0)) for k, i in enumerate(piece) if not cut <= k < cut + gap}):
                new = inside(new); score = fit(new) - 5 - 0.5 * (gap - 1)
                if score > max(top, plain + 3):              # at least one letter better than without a gap
                    best, top = new, score
    return best


def _draw_in(places: dict[int, int], undecided: dict[int, list[int | None]], out: Mapping[int, str], letters: str, reference: str, linked: set[int]) -> None:
    """The residues at an end that stand away from the rest, in stretches too short to mean anything: show them directly beside the rest.

    One or two equal letters are found by chance somewhere in a long reference. The far place stays listed.
    A stretch with four equal letters or more, and at most one different, stays where it is."""
    held = _sure_lines(places, letters, reference)
    fixed = {i for line in held for i in line}
    for line in held:
        for step, first in ((-1, line[0]), (1, line[-1])):   # step leads outward
            piece, i = [], first + step
            while 0 <= i < len(letters) and i not in fixed and i not in out:
                piece.append(i); i += step
            near = next((k for k in piece if k in places), None)
            if i in fixed or near is None or len(piece) > CLEAR_MATCH[0] or abs(places[near] - places[first]) <= abs(near - first):
                continue                                     # between two sure stretches, a whole domain, or not away from the rest
            new = _beside(piece, places[first], step, letters, reference)
            if set(new.values()) & {p for k, p in places.items() if k not in piece}:
                continue
            joins = next((n for n, k in enumerate(piece) if new.get(k) != places[first] + step * (n + 1) or letters[k] != reference[new[k] - 1]), len(piece))
            for n, k in enumerate(piece):                    # the first ``joins`` carry the protein on, letter by letter
                old, p, before = places.pop(k, None), new.get(k), undecided.pop(k, [])
                others = [q for q in dict.fromkeys([old, *before]) if q is not None and q != p]
                if p is None:                                # the one or few that the better fit skips, or no room
                    if others:
                        undecided[k] = others
                    continue
                places[k] = p
                none = [None] if n >= joins and (k not in linked or old is None or None in before) else []
                if others or none:
                    undecided[k] = [*others, *none]
            if len(new) < len(piece):                        # which one is skipped can be a tie
                for k, more in _slides(places, letters, reference).items():
                    if (k in piece or abs(k - first) <= len(piece)) and set(more) - set(undecided.get(k, [])):
                        undecided[k] = [*undecided.get(k, []), *(q for q in more if q not in undecided.get(k, []))]


def _doubt_ends(places: Mapping[int, int], undecided: dict[int, list[int | None]], letters: str, reference: str, linked: set[int], joined: list[bool] | None = None,
                out: Mapping[int, str] | None = None) -> None:
    """An end whose letters mostly differ from a protein that otherwise agrees looks like a tag. Unless the file links it to a
    natural sequence, it keeps its place, marked "or none". The same holds for short pieces that stand apart from the first
    clear stretch. Among seen residues only (``joined`` given) such a gap is ordinary, so a piece that clearly fits stays unmarked.
    A link does not help where such residues, neighbors along the chain, have four misfits or more between them: it then leads to
    another form of the sequence than the one given. A different letter or a residue without a place is one misfit, a jump
    from such a residue to its bonded next neighbor two (so the jump from the protein into its last piece is not counted). A piece
    with six equal letters and at most one other, unknown letters included, stays trusted. ``out`` are the residues left out
    because of a note."""
    same = lambda i: letters[i] == reference[places[i] - 1]
    sure = _sure_lines(places, letters, reference, joined)
    clear = [line for line in sure if sum(map(same, line)) >= CLEAR_MATCH[2]]
    if not clear:
        return
    doubt: set[int] = set()
    for line in _lines(places, joined):                      # a long half-equal stretch is a variable part of the protein, not a tag
        if (line[0] < clear[0][0] or line[-1] > clear[-1][-1]) and (len(line) <= CLEAR_MATCH[0] or 10 * sum(map(same, line)) < 4 * len(line)) \
                and (joined is None or line not in sure):
            doubt.update(line)
    first, last = min(places), max(places)
    for line, outside in ((clear[0], range(first, clear[0][0])), (clear[-1][::-1], range(clear[-1][-1] + 1, last + 1))):
        if any(i in places and i not in doubt for i in outside):
            continue                                         # the protein goes on beyond this stretch
        doubt.update(line[:_unlike(line, places, letters, reference)])
    trusted = doubt & linked
    pieces = _lines({i: places[i] for i in trusted}, joined)
    plainly = {i for line in pieces if (n := sum(map(same, line))) >= ISLAND and len(line) - n <= 1 for i in line}
    loose = trusted | {i for i in linked if i not in places and i not in (out or {})}
    for i in sorted(loose):
        if i - 1 not in loose:                               # each run of such residues is judged as a whole
            run = [i]
            while run[-1] + 1 in loose:
                run.append(run[-1] + 1)
            known = [k for k in run if letters[k] in KNOWN_LETTERS and (k not in places or reference[places[k] - 1] in KNOWN_LETTERS)]
            fits = sum(k in places and same(k) for k in known)
            jumps = sum(k in places and k + 1 in places and places[k + 1] != places[k] + 1 and (joined is None or joined[k]) for k in run)
            if len(known) - fits + 2 * jumps >= WHOLE_MATCH:
                trusted -= set(run) - plainly
    for i in doubt - trusted:
        if None not in undecided.get(i, []):
            undecided[i] = [*undecided.get(i, []), None]


def place_polymer(letters: str, reference: str, told: Mapping[str, Any] | None = None, numbers: list[int] | None = None) -> tuple[dict[int, int], dict[int, list[int | None]], dict[int, str]]:
    """Place the whole sequence a file declares. Returns the places, the undecided ones, and the residues that have none because of a note."""
    return _place_polymer(letters, reference, told, numbers)[:3]


def _place_polymer(letters: str, reference: str, told: Mapping[str, Any] | None, numbers: list[int] | None
                   ) -> tuple[dict[int, int], dict[int, list[int | None]], dict[int, str], set[int]]:
    """The same, and the residues that the file's links leave open."""
    plain, _ = _sequence_map(letters, reference)
    why, silent = _outside_reference(letters, reference, plain, told, numbers or list(range(1, len(letters) + 1)))
    if not why:
        loose = _slides(plain, letters, reference)
        _carry_on(plain, loose, len(reference))
        linked = _linked(told, numbers or list(range(1, len(letters) + 1)))
        early, marked = dict(plain), dict(loose)
        _mark_unlinked(early, marked, letters, reference, silent)
        _draw_in(plain, loose, {}, letters, reference, linked)
        _doubt_ends(plain, loose, letters, reference, linked)
        _mark_unlinked(plain, loose, letters, reference, silent)
        for i, others in marked.items():                     # a longer neighbor does not make a residue that stayed any surer
            if None in others and i in plain and early.get(i) == plain[i] and None not in loose.get(i, []):
                loose[i] = [*loose.get(i, []), None]
        return plain, loose, {}, silent
    hidden = "".join("*" if i in why else x for i, x in enumerate(letters))      # a letter that matches nothing
    places = {i: p for i, p in _sequence_map(hidden, reference)[0].items() if i not in why}
    undecided = _slides(places, hidden, reference)
    _carry_on(places, undecided, len(reference))
    _hold_ends(places, undecided, why, len(reference))
    _cut_off(places, undecided, why, letters, reference)
    linked = _linked(told, numbers or list(range(1, len(letters) + 1)))
    parents = {i: p for i, n in enumerate(numbers or range(1, len(letters) + 1)) if (p := (told or {}).get("parents", {}).get(n))}
    early = dict(places)
    _same_letter_beside(early, letters, reference, why, None, parents)
    _draw_in(places, undecided, why, letters, reference, linked)
    _doubt_ends(places, undecided, letters, reference, linked, None, why)
    undecided.update(_same_letter_beside(places, letters, reference, why, None, parents))
    for i in set(why) & set(places):                         # the file calls it added; it has this place only because the end was drawn in
        if early.get(i) != places[i] and None not in undecided.get(i, []):
            undecided[i] = [*undecided.get(i, []), None]
    _mark_unlinked(places, undecided, letters, reference, silent)
    return places, undecided, {i: w for i, w in why.items() if i not in places}, silent


def _place_observed(observed: str, reference: str, joined: list[bool]) -> tuple[dict[int, int], dict[int, list[int | None]]]:
    """Without position labels: by letters, with bonded residues kept side by side."""
    mapping, _ = _sequence_map(observed, reference)
    if not mapping:
        return {}, {}
    matched = lambda places: sum(reference[p - 1] == observed[i] for i, p in places.items())
    new, undecided = _place_runs(observed, reference, joined, mapping)
    if matched(new) < matched(mapping):           # a stretch without room must not push its neighbors away
        new, undecided = _place_runs(observed, reference, joined, mapping, whole=False)
    for i, others in _slides(new, observed, reference, joined).items():
        undecided[i] = sorted({*undecided.get(i, []), *others}, key=lambda x: (x is None, x or 0))
    return new, undecided


def _place(observed: str, reference: str | None, labels: list[int | None] | None, polymer: str | None, joined: list[bool] | None,
           told: Mapping[str, Any] | None, numbers: list[Any] | None) -> tuple[dict[int, int], dict[str, Any], dict[int, list[int | None]], dict[int, str]]:
    mapping, summary = _sequence_map(observed, reference)
    if reference is None or not mapping:
        return mapping, summary, {}, {}
    why: dict[int, str] = {}
    silent: set[int] = set()
    if polymer and labels and all(l and l <= len(polymer) for l in labels) \
            and sum(polymer[l - 1] == o for l, o in zip(labels, observed)) >= LABEL_AGREEMENT * len(observed):
        whole, loose, none, silent = _place_polymer(polymer, reference, told, None)
        new = {i: whole[l - 1] for i, l in enumerate(labels) if l - 1 in whole}
        undecided = {i: loose[l - 1] for i, l in enumerate(labels) if l - 1 in loose}
        why = {i: none[l - 1] for i, l in enumerate(labels) if l - 1 in none}
    elif joined is not None:
        why, silent = _outside_reference(observed, reference, mapping, told, numbers or labels or []) if told and (numbers or labels) else ({}, set())
        if why:
            own = [i for i in range(len(observed)) if i not in why]
            places, open_ = _place_observed("".join(observed[i] for i in own), reference,
                                            [joined[i] and i + 1 not in why for i in own])
            new, undecided = {own[i]: p for i, p in places.items()}, {own[i]: o for i, o in open_.items()}
            _hold_ends(new, undecided, why, len(reference), joined)
            _cut_off(new, undecided, why, observed, reference)
            undecided.update(_same_letter_beside(new, observed, reference, why, joined))
            why = {i: w for i, w in why.items() if i not in new}
        else:
            new, undecided = _place_observed(observed, reference, joined)
        if new:
            _doubt_ends(new, undecided, observed, reference, _linked(told, numbers or labels or [None] * len(observed)), joined, why)
        _mark_unlinked(new, undecided, observed, reference, silent, joined)
    else:
        return mapping, summary, {}, {}
    if new != mapping:
        mapping, summary = new, _summary(new, observed, reference)
    if why:
        summary["left_out_residues"] = len(why)
    if silent:
        summary["sequence_links"] = "unreadable" if (told or {}).get("unread") else "incomplete"
    return mapping, summary, undecided, why


def place_on_reference(observed: str, reference: str | None, *, labels: list[int | None] | None = None,
                       polymer: str | None = None, joined: list[bool] | None = None,
                       told: Mapping[str, Any] | None = None) -> tuple[dict[int, int], dict[str, Any], dict[int, list[int | None]]]:
    """Reference position of every observed residue.

    Letters alone cannot say on which side of a missing stretch a residue stands when the same letter is on both sides.
    ``labels`` and ``polymer`` are the file's own positions and its whole sequence: that sequence is placed and each residue
    read off by its label. Without them ``joined`` (is residue i bonded to i+1) keeps bonded residues together. The third
    value lists residues that fit more than one place equally well; their position is one of several, not a finding.
    ``told`` is what the file says about added residues, by label; those get no position unless the reference contains them."""
    return _place(observed, reference, labels, polymer, joined, told, None)[:3]


def _polymers(entities: Any, numbers: Any, monomers: Any) -> dict[str, str]:
    """The whole sequence the file declares for each entity, one letter for each position."""
    found: dict[str, dict[int, str]] = {}
    for entity, number, monomer in zip(entities, numbers, monomers):
        if str(number).isdigit():
            name = str(monomer).strip().strip("'\"").upper()
            found.setdefault(str(entity), {}).setdefault(int(number), AA3.get(MODIFIED_PARENTS.get(name, name), "X"))
    return {e: "".join(row[n] for n in sorted(row)) for e, row in found.items() if sorted(row) == list(range(1, len(row) + 1))}


def _place_chain(chain_id: str, amino: list[Any], observed: str, reference: str | None, identities: Mapping[Any, Mapping[str, Any]],
                 polymers: Mapping[str, str], notes: Mapping[str, Mapping[str, Any]] | None = None
                 ) -> tuple[dict[int, int], dict[str, Any], dict[int, list[int | None]], dict[int, str]]:
    """Places, summary, undecided residues, and the residues without a place because the file calls them added."""
    rows = [identities.get((chain_id, int(r.id[1]), str(r.id[2]).strip()), {}) for r in amino]
    entities = {str(x.get("entity_id", "")) for x in rows}
    entity = next(iter(entities)) if len(entities) == 1 else None
    links = [_link(p, q) for p, q in zip(amino, amino[1:])]
    by_label = any(x.get("label_seq_id") for x in rows)
    return _place(observed, reference, [x.get("label_seq_id") for x in rows], polymers.get(entity) if entity is not None else None,
                  [bool(x and not x[0]) for x in links] + [False], (notes or {}).get(entity if by_label else chain_id),
                  None if by_label else [(int(r.id[1]), str(r.id[2]).strip()) for r in amino])


def protein_chain_ids(structure_path: str | Path, *, model_index: int = 0, file_name: str | None = None) -> list[str]:
    """Return the chain IDs in one model that hold at least one amino-acid residue.

    The residues are read exactly as ``analyze`` reads them. ``file_name`` supplies the
    format when the path itself has no extension (a content-addressed copy).
    """
    path = Path(structure_path)
    try:
        structure, _ = _parser(path, file_name)
    except Exception as exc:
        raise InputError(f"structure cannot be parsed: {type(exc).__name__}: {exc}") from exc
    models = list(structure.get_models())
    if not models or model_index < 0 or model_index >= len(models):
        raise InputError(f"model index {model_index} is outside the structure's models")
    return sorted(str(ch.id) for ch in models[model_index] if _coordinate_residues(ch))


def _pae_summary(raw: Any, residue_count: int | None = None) -> dict[str, Any]:
    if raw is None:
        return {"state": "unevaluated", "detail": "no PAE supplied"}
    matrix = raw
    if isinstance(raw, list) and raw and isinstance(raw[0], dict):
        matrix = raw[0].get("predicted_aligned_error")
    elif isinstance(raw, dict):
        matrix = raw.get("predicted_aligned_error", raw.get("pae"))
    try:
        array = np.asarray(matrix, dtype=float)
    except (TypeError, ValueError) as exc:
        raise InputError(f"PAE is not numeric: {exc}") from exc
    if array.ndim != 2 or array.shape[0] != array.shape[1] or array.size == 0:
        raise InputError("PAE must be a non-empty square matrix")
    if residue_count is not None and array.shape[0] != residue_count:
        raise InputError(
            f"PAE is {array.shape[0]} x {array.shape[0]} but the selected model has {residue_count} "
            "amino-acid residues; a PAE matrix must match the model it describes")
    return {
        "state": "evaluated",
        "size": int(array.shape[0]),
        "mean_angstrom": round(float(array.mean()), 6),
        "max_angstrom": round(float(array.max()), 6),
    }


def analyze(
    structure_path: str | Path,
    *,
    subject_id: str | None = None,
    provenance: Mapping[str, Any] | None = None,
    reference_sequence: str | None = None,
    reference_id: str | None = None,
    pae: Any = None,
    validation_report: Mapping[str, Any] | None = None,
    model_index: int = 0,
    chain: str | None = None,
    chemical_reference: str | Path | None = None,
    per_chain: bool = False,
) -> dict[str, Any]:
    path = Path(structure_path)
    if per_chain and chain:
        raise InputError("choose either one chain or per-chain mapping, not both")
    if not path.is_file():
        raise InputError(f"structure not found: {path}")
    report_warnings: list[str] = []
    if validation_report is not None:
        validation_report, report_warnings = check_report_identity(validation_report, path)
    gemmi_metadata = _gemmi_metadata(path)
    try:
        structure, fmt = _parser(path)
    except Exception as exc:
        raise InputError(f"structure cannot be parsed: {type(exc).__name__}: {exc}") from exc
    models = list(structure.get_models())
    if not models:
        raise InputError("structure contains no models")
    if model_index < 0 or model_index >= len(models):
        raise InputError(f"model index {model_index} is outside 0..{len(models)-1}")

    prov, warnings = _provenance(provenance, path)
    warnings += report_warnings
    model = models[model_index]
    available_chains = sorted(str(c.id) for c in model)
    if chain and chain not in available_chains:
        raise InputError(f"chain {chain!r} not found; available: {available_chains}")

    residues: list[dict[str, Any]] = []
    chain_summaries: list[dict[str, Any]] = []
    sequence_offset = 0
    observed_all = ""
    chain_entries: list[tuple[str, list[Any], str]] = []
    nucleic_counts: dict[str, int] = {}
    for ch in sorted(model, key=lambda item: str(item.id)):
        if chain and str(ch.id) != chain:
            continue
        amino = _coordinate_residues(ch)
        observed = "".join(_sequence_letter(r) for r in amino)
        observed_all += observed
        chain_entries.append((str(ch.id), amino, observed))
        nucleic = nucleic_counts[str(ch.id)] = _nucleic_acid_residues(ch)
        if nucleic:
            warnings.append(
                f"chain {ch.id}: {nucleic} DNA/RNA residue(s) left out of the protein sequence; "
                "they are not counted as non-standard amino acids")

    # A single-copy reference aligned against several concatenated chains spreads
    # across them: position 1 lands in one chain, position 2 in the next, and
    # `coverage_fraction` -- computed over the set of mapped reference positions --
    # still reports 1.0. The manifest then looks authoritative while the per-chain
    # residue map is unusable, which is how a 30-entry survey once produced an
    # "exactly one chain per entry" pattern that was an artefact of this line.
    #
    # This warns rather than refuses. Refusing would be the stronger fix, but one
    # adopted qualification record (the declared clean multichain control) runs with
    # no chain selected and carries a frozen coverage_fraction, and the panel's
    # immutability policy forbids editing a threshold in place. Making the ambiguity
    # visible costs nothing; changing the number requires a new collection version.
    if chain is None and not per_chain and len(chain_entries) > 1:
        warnings.append(
            "reference mapped across "
            + str(len(chain_entries))
            + " concatenated chains ("
            + ", ".join(cid for cid, _, _ in chain_entries)
            + ") because no --chain was selected; per-chain residue identity is not "
            "established and coverage_fraction counts distinct reference positions "
            "across the concatenation, not coverage of any one chain. Re-run once per "
            "chain for a usable residue map."
        )

    chain_maps: dict[str, tuple[dict[int, int], dict[str, Any]]] = {}
    undecided: dict[tuple[str, int], list[int | None]] = {}
    declared = (gemmi_metadata["residue_identity"], gemmi_metadata.get("polymers", {}), gemmi_metadata.get("notes", {}))
    left_out: dict[tuple[str, int], str] = {}
    if per_chain:
        # Opt-in: the reference is aligned to each protein chain on its own, so every
        # chain gets its own residue map and coverage figure. There is no single
        # whole-file coverage number in this mode.
        mapping = {}
        for chain_id, amino, observed in chain_entries:
            if amino:
                placed, summary, open_, none = _place_chain(chain_id, amino, observed, reference_sequence, *declared)
                left_out.update({(chain_id, i): why for i, why in none.items()})
                if open_:
                    summary["undecided_residues"] = len(open_)
                    undecided.update({(chain_id, i): others for i, others in open_.items()})
                chain_maps[chain_id] = placed, summary
            else:
                chain_maps[chain_id] = {}, {"state": "unevaluated", "detail": "no amino-acid residues in this chain"}
        protein_chains = [cid for cid, amino, _ in chain_entries if amino]
        completeness = ({"state": "unevaluated", "detail": "no reference sequence supplied"} if reference_sequence is None
                        else {"state": "evaluated_per_chain", "protein_chains": protein_chains,
                              "detail": "one reference map per protein chain; see each chain summary's completeness"})
    else:
        with_residues = [entry for entry in chain_entries if entry[1]]
        if len(with_residues) == 1:
            mapping, completeness, open_, none = _place_chain(*with_residues[0], reference_sequence, *declared)
            left_out.update({(with_residues[0][0], i): why for i, why in none.items()})
            if open_:
                completeness["undecided_residues"] = len(open_)
                undecided.update({(with_residues[0][0], i): others for i, others in open_.items()})
        else:
            mapping, completeness = _sequence_map(observed_all, reference_sequence)
    if undecided:
        warnings.append(
            f"{len(undecided)} residue(s) fit more than one place in the reference sequence about equally well; neither the file's "
            "position labels nor its bonds can settle it, so the position given is one of several")
    links = {s.get("sequence_links") for s in (completeness, *(s for _, s in chain_maps.values()))} - {None}
    if links:
        warnings.append(
            ("a link from this file to a sequence database is missing or cannot be read" if "unreadable" in links
             else "the file links only a part of this protein to a sequence database")
            + "; where the file says nothing, letters alone decide the position, and a residue that may not belong to the protein is marked \"or none\"")
    if left_out:
        kinds = sorted(set(left_out.values()))
        warnings.append(
            f"{len(left_out)} residue(s) have no position in the reference sequence, because the file itself says they are not part of it: "
            + "; ".join(f"{why} ({sum(v == why for v in left_out.values())})" for why in kinds))
    for chain_id, amino, observed in chain_entries:
        missing_backbone = 0
        nonstandard = 0
        # Counted along the bonded chain, so a modified residue the sequence map leaves out is not a gap.
        links = _link_residues(model[chain_id], amino)
        chain_breaks = sum(bool(found and found[0]) for found in map(_link, links, links[1:]))
        for local_index, residue in enumerate(amino):
            atoms = list(residue.get_atoms())
            names = {a.name for a in atoms}
            missing = sorted(BACKBONE - names)
            missing_backbone += bool(missing)
            aa = _sequence_letter(residue)
            nonstandard += residue.resname.upper() not in AA3
            ca = residue["CA"] if "CA" in residue else None
            b_factors = [float(a.bfactor) for a in atoms]
            altlocs = sorted({str(a.altloc).strip() for a in atoms if str(a.altloc).strip()})
            global_index = sequence_offset + local_index
            key = residue.id
            record = {
                "chain_id": chain_id,
                "auth_seq_id": int(key[1]),
                "insertion_code": str(key[2]).strip(),
                "resname": residue.resname,
                "one_letter": aa,
                "chemical_component_id": residue.resname.upper(),
                "normalized_parent_component_id": MODIFIED_PARENTS.get(residue.resname.upper(), residue.resname.upper()),
                "sequence_normalization": "explicit_modified_parent_v1" if residue.resname.upper() in MODIFIED_PARENTS else "unchanged",
                "model_index": model_index,
                "sequence_index": chain_maps[chain_id][0].get(local_index) if per_chain else mapping.get(global_index),
                **({"sequence_index_alternatives": undecided[chain_id, local_index]} if (chain_id, local_index) in undecided else {}),
                **({"no_position_reason": left_out[chain_id, local_index]} if (chain_id, local_index) in left_out else {}),
                "missing_backbone_atoms": missing,
                "altlocs": altlocs,
                "mean_b_factor": round(float(np.mean(b_factors)), 6) if b_factors else None,
                "ca_xyz": [round(float(v), 6) for v in ca.coord] if ca is not None else None,
            }
            identity = gemmi_metadata["residue_identity"].get(
                (chain_id, int(key[1]), str(key[2]).strip()), {}
            )
            record.update({
                "label_asym_id": identity.get("label_asym_id", chain_id if fmt == "pdb" else ""),
                "label_seq_id": identity.get("label_seq_id"),
                "entity_id": identity.get("entity_id", ""),
            })
            if prov["class"] == "predicted" and (
                prov.get("confidence_encoding") == "plddt_in_bfactor"
                or any(name in prov.get("method", "").upper() for name in ("ALPHAFOLD", "COLABFOLD", "OPENFOLD"))
            ):
                record["plddt"] = record["mean_b_factor"]
            residues.append(record)
        chain_summaries.append({
            "chain_id": chain_id,
            "residues": len(amino),
            "sequence": observed,
            "missing_backbone_residues": missing_backbone,
            "nonstandard_residues": nonstandard,
            "chain_breaks": chain_breaks,
            **({"completeness": chain_maps[chain_id][1]} if per_chain else {}),
            **({"nucleic_acid_residues": nucleic_counts[chain_id]} if nucleic_counts[chain_id] else {}),
        })
        sequence_offset += len(amino)

    if not residues:
        raise InputError("selected model/chain contains no amino-acid residues")
    from .chirality import analyze_chirality
    try:
        chirality = analyze_chirality(path, model_index=model_index, chain=chain, reference_manifest=chemical_reference)
    except ImportError:
        if chemical_reference is not None:
            raise InputError("Chemical-reference checks require Gemmi")
        chirality = {"state": "unevaluated", "reason": "gemmi_unavailable", "findings": [], "component_coverage": []}
    return {
        "schema_version": SCHEMA_VERSION,
        "module_id": "structure_quality",
        "subject": {"id": subject_id or reference_id or path.stem},
        "coordinate": {
            "file_name": path.name,
            "sha256": sha256(path),
            "format": fmt,
            "selected_model": model_index,
            "selected_chain": chain,
            **({"chain_mode": "per_chain"} if per_chain else {}),
            "model_count": len(models),
            "chains": available_chains,
            "assemblies": _assemblies(path, fmt),
            "parser": {
                "coordinate_analysis": "biopython",
                "gemmi_validation": gemmi_metadata["state"],
                **({"gemmi_version": gemmi_metadata.get("gemmi_version")} if gemmi_metadata.get("gemmi_version") else {}),
            },
        },
        "input_sha256": {
            "structure": sha256(path),
            **({"provenance": _json_sha256(dict(provenance))} if provenance is not None else {}),
            **({"reference_sequence": hashlib.sha256(reference_sequence.encode("ascii")).hexdigest()}
               if reference_sequence is not None else {}),
            **({"pae": _json_sha256(pae)} if pae is not None else {}),
            **({"external_validation": str(validation_report["sha256"])}
               if validation_report is not None and validation_report.get("sha256") else {}),
            **({"chemical_reference": hashlib.sha256(Path(chemical_reference).read_bytes()).hexdigest()} if chemical_reference else {}),
        },
        "provenance": prov,
        "reference": {"id": reference_id or "", "sequence_supplied": reference_sequence is not None},
        "completeness": completeness,
        "pae": _pae_summary(pae, None if pae is None else sum(len(_coordinate_residues(ch)) for ch in model)),
        "external_validation": dict(validation_report) if validation_report is not None else {
            "state": "missing", "metrics": {},
            "limitations": ["No wwPDB, MolProbity, or Phenix validation report was supplied."],
        },
        "chain_summaries": chain_summaries,
        "chirality": chirality,
        "residues": residues,
        "warnings": warnings,
        "limitations": [
            "Coordinate quality does not establish native conformation or biological function.",
            "Unknown provenance remains unknown; filename/header hints cannot certify experiment.",
            "Completeness is unevaluated without a reference sequence.",
        ],
    }


def _write_json(path: Path, value: Any) -> None:
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def write_outputs(out_dir: str | Path, document: Mapping[str, Any]) -> list[Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    evidence = out / "STRUCTURE_EVIDENCE.json"
    table = out / "RESIDUE_QUALITY.tsv"
    layer = out / "STRUCTURE_LAYER.json"
    run = out / "RUN_MANIFEST.json"
    _write_json(evidence, document)
    fields = ["chain_id", "auth_seq_id", "insertion_code", "label_asym_id", "label_seq_id", "entity_id",
              "resname", "one_letter", "chemical_component_id", "normalized_parent_component_id", "sequence_normalization", "model_index", "sequence_index",
              "missing_backbone_atoms", "altlocs", "mean_b_factor", "plddt", "ca_xyz"]
    with table.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for item in document["residues"]:
            row = dict(item)
            for key in ("missing_backbone_atoms", "altlocs", "ca_xyz"):
                row[key] = ";".join(map(str, row.get(key) or []))
            writer.writerow(row)
    layer_doc = {
        "schema_version": SCHEMA_VERSION,
        "contract_id": "structure_layer_bundle",
        "subject": document["subject"],
        "coordinate_sha256": document["coordinate"]["sha256"],
        "layer_id": "structure_quality",
        "chirality": document.get("chirality", {"state": "unevaluated"}),
        "records": [
            {
                "chain_id": r["chain_id"], "auth_seq_id": r["auth_seq_id"],
                "insertion_code": r["insertion_code"], "metric": "coordinate_quality",
                "state": "limited" if r["missing_backbone_atoms"] else "observed",
                "value": r.get("plddt"),
                "detail": ("missing " + ",".join(r["missing_backbone_atoms"])) if r["missing_backbone_atoms"] else "coordinates observed",
                "source_digest": document["coordinate"]["sha256"],
                "evidence_class": document["provenance"]["class"],
            }
            for r in document["residues"]
        ],
    }
    _write_json(layer, layer_doc)
    _write_json(run, {
        "schema_version": SCHEMA_VERSION,
        "module_id": "structure_quality",
        "version": "0.1.0",
        "input_sha256": document["input_sha256"],
        "parameters": {
            "selected_model": document["coordinate"]["selected_model"],
            "selected_chain": document["coordinate"]["selected_chain"],
            **({"per_chain": True} if document["coordinate"].get("chain_mode") == "per_chain" else {}),
            "provenance_class": document["provenance"]["class"],
            "confidence_encoding": document["provenance"]["confidence_encoding"],
            "reference_sequence_supplied": document["reference"]["sequence_supplied"],
            "pae_state": document["pae"]["state"],
            "external_validation_state": document["external_validation"]["state"],
            "chirality_state": document.get("chirality", {}).get("state", "unevaluated"),
            "chemical_reference_identity": document.get("chirality", {}).get("reference_identity", {}),
        },
        "runtime_versions": {
            "python": platform.python_version(),
            "biopython": Bio.__version__,
            "numpy": np.__version__,
        },
        "optional_runtimes": {
            "gemmi": "available_invoked" if importlib.util.find_spec("gemmi") else "not_available",
            "mkdssp": "available_not_invoked" if shutil.which("mkdssp") else "not_available",
        },
        "outputs": [p.name for p in (evidence, table, layer)],
        "missing_evidence": [
            name for name, state in (("provenance", document["provenance"]["class"]),
                                     ("reference_sequence", document["completeness"]["state"]),
                                     ("community_geometry_validation", document["external_validation"]["state"]),
                                     ("gemmi_coordinate_validation", document["coordinate"]["parser"]["gemmi_validation"]))
            if state in {"unknown", "unevaluated"}
            or (name == "community_geometry_validation" and state == "missing")
            or (name == "gemmi_coordinate_validation" and state == "runtime_missing")
        ],
    })
    return [evidence, table, layer, run]
