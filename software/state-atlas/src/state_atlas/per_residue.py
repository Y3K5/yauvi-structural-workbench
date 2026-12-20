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
FLOOR_MODES = ("global", "per-position")
DEFAULT_FLOOR_MODE = "global"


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


def _parse_domain_ranges(domain_range) -> list[tuple[int, int]] | None:
    """Parse START-END[,START-END...] (or a tuple / list of tuples) into sorted,
    non-overlapping reference-position ranges. A single range stays valid."""
    if domain_range is None:
        return None
    if isinstance(domain_range, str):
        segments = []
        for text in (part.strip() for part in domain_range.split(",")):
            if not text:
                raise InputError(f"domain range has an empty segment: {domain_range!r}")
            try:
                start_text, end_text = text.split("-")
                segments.append((int(start_text), int(end_text)))
            except ValueError as exc:
                raise InputError(f"domain range must be START-END, got {text!r}") from exc
    else:
        items = list(domain_range)
        if not items:
            raise InputError("domain range is empty")
        if all(isinstance(item, (int, np.integer)) for item in items) and len(items) == 2:
            items = [items]  # a single (start, end) pair
        try:
            segments = [(int(start), int(end)) for start, end in items]
        except (TypeError, ValueError) as exc:
            raise InputError(f"domain range must be START-END pairs, got {domain_range!r}") from exc
    for start, end in segments:
        if end < start:
            raise InputError(f"domain range end {end} precedes start {start}")
    segments.sort()
    for (first_start, first_end), (second_start, second_end) in zip(segments, segments[1:]):
        if second_start <= first_end:
            raise InputError(
                f"domain ranges overlap: {first_start}-{first_end} and {second_start}-{second_end}")
    return segments


def _in_ranges(position: int, ranges: list[tuple[int, int]] | None) -> bool:
    return ranges is None or any(start <= position <= end for start, end in ranges)


def _format_ranges(ranges: list[tuple[int, int]]) -> str:
    return ",".join(f"{start}-{end}" for start, end in ranges)


def _superposition_positions(
    query_map: Mapping[int, int], against_map: Mapping[int, int],
    query: dict[str, Any], against: dict[str, Any], domain: list[tuple[int, int]] | None,
) -> list[int]:
    shared = sorted(set(query_map) & set(against_map))
    return [p for p in shared if _in_ranges(p, domain)]


def _deviation_profile(
    query: dict[str, Any], against: dict[str, Any], reference_sequence: str,
    domain: list[tuple[int, int]] | None,
) -> dict[str, Any]:
    query_map = _map_to_reference(query, reference_sequence)
    against_map = _map_to_reference(against, reference_sequence)
    fit_positions = _superposition_positions(query_map, against_map, query, against, domain)
    if len(fit_positions) < 3:
        raise InputError("fewer than three shared residues available for superposition"
                         + (f" within domain {_format_ranges(domain)}" if domain else ""))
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
    copies: Sequence[dict[str, Any]], reference_sequence: str, domain: list[tuple[int, int]] | None,
) -> tuple[dict[str, Any], dict[int, float]]:
    """Pairwise per-residue CA deviation across same-chain copies: the floor below
    which a cross-structure deviation is not interpretable.

    Returns the serialisable summary and, separately, the per-position maximum over
    every position a copy pair shares. The pooled statistics (RMSD, median, p95, p99,
    max) and `per_position_max_A` use only the superposition ranges, exactly as a
    single-range run always has; the all-position map exists so per-position
    thresholds can still be applied to residues left out of the fit (for example
    flexible loops excluded from a multi-range fit)."""
    if len(copies) < 2:
        raise InputError("noise floor needs at least two copies of the same chain")
    pooled: list[float] = []
    per_position_max: dict[int, float] = {}
    per_position_all: dict[int, float] = {}
    pairs: list[dict[str, Any]] = []
    for i in range(len(copies)):
        for j in range(i + 1, len(copies)):
            profile = _deviation_profile(copies[i], copies[j], reference_sequence, domain)
            values = []
            for row in profile["rows"]:
                position = row["uniprot_position"]
                deviation = row["ca_deviation_A"]
                per_position_all[position] = max(per_position_all.get(position, 0.0), deviation)
                if not _in_ranges(position, domain):
                    continue
                values.append(deviation)
                pooled.append(deviation)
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
    summary = {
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
    return summary, per_position_all


def per_residue_deviation(
    manifest: Mapping[str, Any], reference_sequence: str, *,
    query_path: str | Path, query_chain: str,
    against_path: str | Path, against_chain: str,
    domain_range: str | tuple[int, int] | Sequence[tuple[int, int]] | None = None,
    noise_copies: Sequence[tuple[str | Path, str]] = (),
    top_n: int = DEFAULT_TOP_N,
    floor_mode: str = DEFAULT_FLOOR_MODE,
) -> dict[str, Any]:
    """Per-residue cross-structure CA deviation with substitution flagging, an
    optional (multi-range) domain-restricted superposition, and a multi-copy noise
    floor applied either as one global threshold or per position."""
    if floor_mode not in FLOOR_MODES:
        raise InputError(f"floor mode must be one of {', '.join(FLOOR_MODES)}, got {floor_mode!r}")
    if floor_mode == "per-position" and not noise_copies:
        raise InputError("per-position floor mode requires at least two noise copies")
    query_path = Path(query_path)
    against_path = Path(against_path)
    if sha256(query_path) != str(manifest.get("coordinate", {}).get("sha256", "")):
        raise InputError("StructQC manifest checksum does not match query structure")
    cleaned_reference = "".join(c for c in reference_sequence if c.isalpha()).upper()
    domain = _parse_domain_ranges(domain_range)
    query = _load_chain(query_path, query_chain)
    against = _load_chain(against_path, against_chain)
    profile = _deviation_profile(query, against, cleaned_reference, domain)

    noise = None
    per_position_all: dict[int, float] = {}
    global_p99 = None
    if noise_copies:
        copies = [_load_chain(Path(path), chain) for path, chain in noise_copies]
        noise, per_position_all = _noise_floor(copies, cleaned_reference, domain)
        global_p99 = noise["p99_A"]

    # Per-position floor rule (opt-in, --floor-mode per-position):
    #     threshold(p) = max(copy-to-copy deviation at p, floor RMSD)
    # The copy-to-copy deviation at one position is a single noisy draw of that
    # position's variability. With one pair of copies it can be ~0 A by chance, and
    # using it alone would flag nearly every residue, so the pooled floor RMSD (the
    # typical copy-to-copy discrepancy) is the lower bound: a residue is flagged only
    # if it moves more than its own copies did AND more than copies typically differ.
    # RMSD rather than the median because the distribution is heavy-tailed (RMSD is
    # larger than the median, so the bound is not set by the best-agreeing half), and
    # rather than p99 because a few floppy loops must not set the bar for the ordered
    # core: that is the failure of the global rule this mode exists to fix. A position
    # with no copy value (no pair shares it) has no evidence of its own, so it keeps
    # the conservative global p99 and is marked "global_p99_fallback". Copies that are
    # NCS-restrained agree by construction, so any floor is then a lower bound of the
    # true uncertainty. "global" mode applies p99 to every residue, as it always has.
    lower_bound = noise["rmsd_A"] if noise is not None else None
    rows = profile["rows"]
    fallback_rows = 0
    for row in rows:
        if noise is None:
            row["noise_floor_position_A"] = None
            row["noise_floor_threshold_A"] = None
            row["noise_floor_basis"] = None
            row["above_noise_floor"] = None
            row["interpretable"] = None
            continue
        raw = per_position_all.get(row["uniprot_position"])
        raw = round(raw, 6) if raw is not None else None
        if floor_mode == "global":
            threshold, basis = global_p99, "global_p99"
        elif raw is None:
            threshold, basis = global_p99, "global_p99_fallback"
            fallback_rows += 1
        else:
            threshold, basis = max(raw, lower_bound), "per_position"
        above = row["ca_deviation_A"] > threshold
        row["noise_floor_position_A"] = raw
        row["noise_floor_threshold_A"] = threshold
        row["noise_floor_basis"] = basis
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
            "domain": f"uniprot {_format_ranges(domain)}" if domain else "all_shared_ca",
            "ranges": [list(item) for item in domain] if domain else None,
            "uniprot_start": domain[0][0] if domain and len(domain) == 1 else None,
            "uniprot_end": domain[0][1] if domain and len(domain) == 1 else None,
            "residues_used": len(profile["fit_positions"]),
            "rmsd_A": profile["fit_rmsd_A"],
        },
        "substitutions": {"count": len(substitutions), "positions": substitutions},
        "noise_floor": noise,
        "floor_policy": {
            "mode": floor_mode,
            "applied": noise is not None,
            "rule": (None if noise is None else
                     "global p99 of the pooled copy-to-copy deviation, applied to every residue"
                     if floor_mode == "global" else
                     "max(per-position copy-to-copy deviation, floor RMSD); global p99 where a position has no copy value"),
            "global_p99_A": global_p99,
            "lower_bound_A": lower_bound if floor_mode == "per-position" else None,
            "lower_bound_basis": "floor_rmsd" if floor_mode == "per-position" else None,
            "fallback_threshold_A": global_p99 if floor_mode == "per-position" else None,
            "positions_without_floor_value": fallback_rows,
            "statistics_positions": (None if noise is None else
                                     "superposition_ranges" if domain else "all_shared_ca"),
            "per_position_values_cover": (None if noise is None else "all_positions_shared_by_a_copy_pair"),
        },
        "interpretation_threshold_A": global_p99 if floor_mode == "global" else None,
        "per_residue": rows,
        "top_deviations": ranked,
        "limitations": [
            "Per-residue CA deviation describes backbone displacement, not mechanism.",
            "Substituted positions are flagged and excluded from mechanistic interpretation by default.",
            ("Deviations at or below the multi-copy noise floor are reported as not interpretable."
             if noise is not None else
             "No noise floor was supplied; deviations are reported without an interpretability threshold."),
            "Residue correspondence is by sequence alignment; sequence variants and modified residues are reported, not hidden.",
            *(["Per-position floors come from few copies: a position whose copies agree by chance is held to at least the floor RMSD, "
               "and a position no copy pair shares falls back to the global p99."] if floor_mode == "per-position" else []),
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
                  "b_factor_query", "b_factor_against", "above_noise_floor", "interpretable",
                  "noise_floor_position_A", "noise_floor_threshold_A", "noise_floor_basis"]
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
                       "floor_policy": document["floor_policy"],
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
