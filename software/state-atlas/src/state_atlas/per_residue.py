from __future__ import annotations

import csv
import importlib.metadata
import importlib.util
import json
import platform
from pathlib import Path
from typing import Any, Mapping, Sequence

import Bio
import numpy as np
from Bio import Align
from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser

from .core import InputError, SCHEMA_VERSION, _json, _json_sha256, read_json, sha256

PER_RESIDUE_SCHEMA_VERSION = "1.0"
DEFAULT_TOP_N = 15
NOISE_THRESHOLD_PERCENTILE = 99


def _one_letter(resname: str) -> str:
    """Map a residue name to one letter, resolving modified residues (CSD->C)."""
    return protein_letters_3to1_extended.get(resname.upper(), "X")


def _is_amino_acid(resname: str) -> bool:
    return resname.upper() in protein_letters_3to1_extended


def _mean_b_factor(residue) -> float | None:
    values = [float(atom.get_bfactor()) for atom in residue if atom.element != "H"]
    return float(np.mean(values)) if values else None


def _parse_structure(path: Path):
    try:
        parser = MMCIFParser(QUIET=True) if path.name.lower().endswith((".cif", ".mmcif")) else PDBParser(QUIET=True)
        return parser.get_structure("per_residue", str(path))
    except Exception as exc:  # Bio.PDB raises a wide range of parser-specific errors.
        raise InputError(f"cannot parse structure {path.name}: {type(exc).__name__}: {exc}") from exc


def _load_chain(path: Path, chain: str) -> dict[str, Any]:
    """Return ordered CA residues for one chain, including modified amino acids.

    Unlike the whole-chain ensemble loader, this keeps HETATM amino acids such as
    CSD (oxidised cysteine) that sit inside the polymer, because excluding them
    would drop genuine catalytic residues from the correspondence.
    """
    structure = _parse_structure(path)
    model = next(iter(structure), None)
    if model is None:
        raise InputError(f"no models found in {path.name}")
    if chain not in {str(ch.id) for ch in model}:
        raise InputError(f"chain {chain} not found in {path.name}")
    residues = []
    for residue in model[chain]:
        if not _is_amino_acid(residue.resname) or "CA" not in residue:
            continue
        ca = residue["CA"]
        residues.append({
            "auth_seq_id": int(residue.id[1]),
            "insertion_code": str(residue.id[2]).strip(),
            "resname": residue.resname.upper(),
            "one_letter": _one_letter(residue.resname),
            "ca": np.asarray(ca.get_coord(), dtype=float),
            "b_factor": _mean_b_factor(residue),
        })
    if len(residues) < 3:
        raise InputError(f"chain {chain} in {path.name} has fewer than three CA residues")
    return {"path": path, "chain": chain, "residues": residues,
            "sequence": "".join(r["one_letter"] for r in residues)}


def _aligner() -> Align.PairwiseAligner:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -11
    aligner.extend_gap_score = -1
    return aligner


def _map_to_reference(chain: dict[str, Any], reference_sequence: str) -> dict[int, int]:
    """Map 1-based reference positions to residue indices by global alignment.

    Correspondence is established by sequence alignment, not by assuming shared
    numbering, so offset numbering, gaps, and insertions are handled.
    """
    cleaned = "".join(c for c in reference_sequence if c.isalpha()).upper()
    if len(cleaned) < 3:
        raise InputError("reference sequence has fewer than three residues")
    try:
        alignment = _aligner().align(cleaned, chain["sequence"])[0]
    except Exception as exc:
        raise InputError(f"reference alignment failed: {type(exc).__name__}: {exc}") from exc
    mapping: dict[int, int] = {}
    for (ref_start, ref_end), (res_start, res_end) in zip(alignment.aligned[0], alignment.aligned[1]):
        for offset in range(ref_end - ref_start):
            mapping[int(ref_start + offset + 1)] = int(res_start + offset)
    return mapping


def _kabsch(moving: np.ndarray, fixed: np.ndarray):
    """Return a transform placing moving onto fixed, and the fit RMSD."""
    moving_center = moving.mean(axis=0)
    fixed_center = fixed.mean(axis=0)
    x, y = moving - moving_center, fixed - fixed_center
    u, _singular, vt = np.linalg.svd(x.T @ y)
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    rmsd = float(np.sqrt(np.mean(np.sum(((x @ rotation) - y) ** 2, axis=1))))

    def transform(points: np.ndarray) -> np.ndarray:
        return (points - moving_center) @ rotation + fixed_center

    return transform, rmsd


def _parse_domain_range(domain_range: str | tuple[int, int] | None) -> tuple[int, int] | None:
    if domain_range is None:
        return None
    if isinstance(domain_range, (tuple, list)):
        start, end = int(domain_range[0]), int(domain_range[1])
    else:
        try:
            start_text, end_text = str(domain_range).split("-")
            start, end = int(start_text), int(end_text)
        except ValueError as exc:
            raise InputError(f"domain range must be START-END, got {domain_range!r}") from exc
    if end < start:
        raise InputError(f"domain range end {end} precedes start {start}")
    return start, end


def _superposition_positions(
    query_map: Mapping[int, int], against_map: Mapping[int, int],
    query: dict[str, Any], against: dict[str, Any], domain: tuple[int, int] | None,
) -> list[int]:
    shared = sorted(set(query_map) & set(against_map))
    if domain is not None:
        shared = [p for p in shared if domain[0] <= p <= domain[1]]
    return shared


def _deviation_profile(
    query: dict[str, Any], against: dict[str, Any], reference_sequence: str,
    domain: tuple[int, int] | None,
) -> dict[str, Any]:
    query_map = _map_to_reference(query, reference_sequence)
    against_map = _map_to_reference(against, reference_sequence)
    fit_positions = _superposition_positions(query_map, against_map, query, against, domain)
    if len(fit_positions) < 3:
        raise InputError("fewer than three shared residues available for superposition"
                         + (f" within domain {domain[0]}-{domain[1]}" if domain else ""))
    moving = np.asarray([query["residues"][query_map[p]]["ca"] for p in fit_positions])
    fixed = np.asarray([against["residues"][against_map[p]]["ca"] for p in fit_positions])
    transform, fit_rmsd = _kabsch(moving, fixed)
    shared_all = sorted(set(query_map) & set(against_map))
    rows = []
    for position in shared_all:
        qr = query["residues"][query_map[position]]
        ar = against["residues"][against_map[position]]
        deviation = float(np.linalg.norm(transform(qr["ca"]) - ar["ca"]))
        aa_reference = reference_sequence[position - 1] if position - 1 < len(reference_sequence) else "X"
        rows.append({
            "uniprot_position": position,
            "query_auth_seq_id": qr["auth_seq_id"],
            "query_insertion_code": qr["insertion_code"],
            "against_auth_seq_id": ar["auth_seq_id"],
            "against_insertion_code": ar["insertion_code"],
            "aa_reference": aa_reference,
            "aa_query": qr["one_letter"],
            "aa_against": ar["one_letter"],
            "substituted": not (qr["one_letter"] == ar["one_letter"] == aa_reference),
            "in_superposition_domain": position in fit_positions,
            "ca_deviation_A": round(deviation, 6),
            "b_factor_query": round(qr["b_factor"], 2) if qr["b_factor"] is not None else None,
            "b_factor_against": round(ar["b_factor"], 2) if ar["b_factor"] is not None else None,
        })
    return {"rows": rows, "fit_positions": fit_positions, "fit_rmsd_A": round(fit_rmsd, 6),
            "query_map": query_map, "against_map": against_map}


def _noise_floor(
    copies: Sequence[dict[str, Any]], reference_sequence: str, domain: tuple[int, int] | None,
) -> dict[str, Any]:
    """Pairwise per-residue CA deviation across same-chain copies: the floor below
    which a cross-structure deviation is not interpretable."""
    if len(copies) < 2:
        raise InputError("noise floor needs at least two copies of the same chain")
    pooled: list[float] = []
    per_position_max: dict[int, float] = {}
    pairs: list[dict[str, Any]] = []
    for i in range(len(copies)):
        for j in range(i + 1, len(copies)):
            profile = _deviation_profile(copies[i], copies[j], reference_sequence, domain)
            values = []
            for row in profile["rows"]:
                if domain is not None and not (domain[0] <= row["uniprot_position"] <= domain[1]):
                    continue
                deviation = row["ca_deviation_A"]
                values.append(deviation)
                pooled.append(deviation)
                position = row["uniprot_position"]
                per_position_max[position] = max(per_position_max.get(position, 0.0), deviation)
            array = np.asarray(values)
            pairs.append({
                "copies": [f"{copies[i]['chain']}", f"{copies[j]['chain']}"],
                "n": int(array.size),
                "rmsd_A": round(float(np.sqrt(np.mean(array ** 2))), 6),
                "p99_A": round(float(np.percentile(array, NOISE_THRESHOLD_PERCENTILE)), 6),
                "max_A": round(float(array.max()), 6),
            })
    pooled_array = np.asarray(pooled)
    argmax_index = int(pooled_array.argmax())
    return {
        "source_pairs": [pair["copies"] for pair in pairs],
        "pairs": pairs,
        "domain_restricted": domain is not None,
        "n": int(pooled_array.size),
        "rmsd_A": round(float(np.sqrt(np.mean(pooled_array ** 2))), 6),
        "mean_A": round(float(pooled_array.mean()), 6),
        "median_A": round(float(np.median(pooled_array)), 6),
        "p95_A": round(float(np.percentile(pooled_array, 95)), 6),
        "p99_A": round(float(np.percentile(pooled_array, NOISE_THRESHOLD_PERCENTILE)), 6),
        "max_A": round(float(pooled_array.max()), 6),
        "threshold_basis": f"p{NOISE_THRESHOLD_PERCENTILE}",
        "per_position_max_A": {str(k): round(v, 6) for k, v in sorted(per_position_max.items())},
    }


def per_residue_deviation(
    manifest: Mapping[str, Any], reference_sequence: str, *,
    query_path: str | Path, query_chain: str,
    against_path: str | Path, against_chain: str,
    domain_range: str | tuple[int, int] | None = None,
    noise_copies: Sequence[tuple[str | Path, str]] = (),
    top_n: int = DEFAULT_TOP_N,
) -> dict[str, Any]:
    """Per-residue cross-structure CA deviation with substitution flagging, an
    optional domain-restricted superposition, and a multi-copy noise floor."""
    query_path = Path(query_path)
    against_path = Path(against_path)
    if sha256(query_path) != str(manifest.get("coordinate", {}).get("sha256", "")):
        raise InputError("StructQC manifest checksum does not match query structure")
    cleaned_reference = "".join(c for c in reference_sequence if c.isalpha()).upper()
    domain = _parse_domain_range(domain_range)
    query = _load_chain(query_path, query_chain)
    against = _load_chain(against_path, against_chain)
    profile = _deviation_profile(query, against, cleaned_reference, domain)

    noise = None
    threshold = None
    if noise_copies:
        copies = [_load_chain(Path(path), chain) for path, chain in noise_copies]
        noise = _noise_floor(copies, cleaned_reference, domain)
        threshold = noise["p99_A"]

    rows = profile["rows"]
    for row in rows:
        if threshold is None:
            row["above_noise_floor"] = None
            row["interpretable"] = None if row["substituted"] else None
        else:
            above = row["ca_deviation_A"] > threshold
            row["above_noise_floor"] = above
            row["interpretable"] = bool(above and not row["substituted"])

    ranked = sorted(rows, key=lambda r: r["ca_deviation_A"], reverse=True)[:max(top_n, 0)]
    substitutions = [{"uniprot_position": r["uniprot_position"], "aa_reference": r["aa_reference"],
                      "aa_query": r["aa_query"], "aa_against": r["aa_against"]}
                     for r in rows if r["substituted"]]

    input_sha256 = {
        "query_structure": sha256(query_path),
        "against_structure": sha256(against_path),
        "structure_evidence_manifest": _json_sha256(manifest),
        "reference_sequence": _json_sha256(cleaned_reference),
    }
    for path, chain in noise_copies:
        input_sha256[f"noise_{chain}"] = sha256(Path(path))

    return {
        "schema_version": SCHEMA_VERSION,
        "per_residue_schema_version": PER_RESIDUE_SCHEMA_VERSION,
        "module_id": "conformational_state",
        "capability": "per_residue_cross_structure_deviation",
        "subject": manifest["subject"],
        "coordinate_sha256": manifest["coordinate"]["sha256"],
        "input_sha256": input_sha256,
        "query": {"structure": query_path.name, "chain": query_chain, "residues": len(query["residues"]),
                  "sha256": input_sha256["query_structure"]},
        "against": {"structure": against_path.name, "chain": against_chain, "residues": len(against["residues"]),
                    "sha256": input_sha256["against_structure"]},
        "correspondence": {"method": "global_pairwise_blosum62",
                           "query_positions_mapped": len(profile["query_map"]),
                           "against_positions_mapped": len(profile["against_map"]),
                           "shared_positions": len(rows)},
        "superposition": {
            "method": "kabsch_ca",
            "domain": f"uniprot {domain[0]}-{domain[1]}" if domain else "all_shared_ca",
            "uniprot_start": domain[0] if domain else None,
            "uniprot_end": domain[1] if domain else None,
            "residues_used": len(profile["fit_positions"]),
            "rmsd_A": profile["fit_rmsd_A"],
        },
        "substitutions": {"count": len(substitutions), "positions": substitutions},
        "noise_floor": noise,
        "interpretation_threshold_A": threshold,
        "per_residue": rows,
        "top_deviations": ranked,
        "limitations": [
            "Per-residue CA deviation describes backbone displacement, not mechanism.",
            "Substituted positions are flagged and excluded from mechanistic interpretation by default.",
            ("Deviations at or below the multi-copy noise floor are reported as not interpretable."
             if noise is not None else
             "No noise floor was supplied; deviations are reported without an interpretability threshold."),
            "Residue correspondence is by sequence alignment; sequence variants and modified residues are reported, not hidden.",
        ],
    }


def write_per_residue_outputs(out_dir: str | Path, document: Mapping[str, Any]) -> list[Path]:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    summary = out / "PER_RESIDUE_DEVIATION.json"
    table = out / "PER_RESIDUE_DEVIATION.tsv"
    top = out / "TOP_DEVIATIONS.tsv"
    run = out / "RUN_MANIFEST.json"
    _json(summary, document)
    row_fields = ["uniprot_position", "query_auth_seq_id", "query_insertion_code",
                  "against_auth_seq_id", "against_insertion_code", "aa_reference", "aa_query",
                  "aa_against", "substituted", "in_superposition_domain", "ca_deviation_A",
                  "b_factor_query", "b_factor_against", "above_noise_floor", "interpretable"]
    _write_tsv(table, row_fields, document["per_residue"])
    _write_tsv(top, row_fields, document["top_deviations"])
    _json(run, {
        "schema_version": SCHEMA_VERSION, "module_id": "conformational_state",
        "capability": "per_residue_cross_structure_deviation",
        "per_residue_schema_version": PER_RESIDUE_SCHEMA_VERSION,
        "input_sha256": document["input_sha256"],
        "parameters": {"query": document["query"], "against": document["against"],
                       "superposition": document["superposition"],
                       "noise_floor_pairs": document["noise_floor"]["source_pairs"] if document["noise_floor"] else [],
                       "interpretation_threshold_A": document["interpretation_threshold_A"]},
        "runtime_versions": {"python": platform.python_version(), "biopython": Bio.__version__,
                             "numpy": np.__version__},
        "outputs": [summary.name, table.name, top.name],
        "limitations": document["limitations"],
    })
    return [summary, table, top, run]


def _write_tsv(path: Path, fields: list[str], rows) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
