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
DEFAULT_TERMINUS_WINDOW = 2
CHAIN_BREAK_CA_DISTANCE_A = 4.5  # consecutive residues further apart than this are not bonded (trans ~3.8 A, cis ~2.9 A)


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


def _chain_segments(chain: dict[str, Any], mapping: Mapping[int, int]) -> list[list[int]]:
    """Split the observed, reference-mapped residues of a chain into bonded segments.

    A new segment starts where reference positions are not consecutive (residues
    missing from the model, or removed by cleavage), where the residues are not
    consecutive in the chain (an insertion relative to the reference), or where the
    CA-CA distance is too long for a peptide bond."""
    positions = sorted(mapping)
    if not positions:
        return []
    segments = [[positions[0]]]
    for previous, current in zip(positions, positions[1:]):
        first, second = mapping[previous], mapping[current]
        distance = float(np.linalg.norm(chain["residues"][second]["ca"] - chain["residues"][first]["ca"]))
        broken = (current - previous != 1 or second - first != 1 or distance > CHAIN_BREAK_CA_DISTANCE_A)
        if broken:
            segments.append([current])
        else:
            segments[-1].append(current)
    return segments


def _end_proximity(segments: Sequence[Sequence[int]], window: int) -> dict[int, set[str]]:
    """Reference position -> {"terminus", "chain_break"} for the last `window`
    observed residues at every free end. The outer ends of the first and last
    segment are chain termini; every end created by a gap is a chain break (both
    sides of it)."""
    flagged: dict[int, set[str]] = {}
    if window <= 0:
        return flagged
    for index, segment in enumerate(segments):
        head_kind = "terminus" if index == 0 else "chain_break"
        tail_kind = "terminus" if index == len(segments) - 1 else "chain_break"
        for position in segment[:window]:
            flagged.setdefault(position, set()).add(head_kind)
        for position in segment[-window:]:
            flagged.setdefault(position, set()).add(tail_kind)
    return flagged


def _noise_floor(
    copies: Sequence[dict[str, Any]], reference_sequence: str, domain: list[tuple[int, int]] | None,
    *, pairs: Sequence[tuple[int, int]] | None = None, labels: Sequence[str] | None = None,
) -> tuple[dict[str, Any], dict[int, float]]:
    """Pairwise per-residue CA deviation across same-chain copies: the floor below
    which a cross-structure deviation is not interpretable.

    Returns the serialisable summary and, separately, the per-position maximum over
    every position a copy pair shares. The pooled statistics (RMSD, median, p95, p99,
    max) and `per_position_max_A` use only the superposition ranges, exactly as a
    single-range run always has; the all-position map exists so per-position
    thresholds can still be applied to residues left out of the fit (for example
    flexible loops excluded from a multi-range fit).

    By default every pair of `copies` is compared (same-crystal noise copies). A
    cross-crystal reference floor passes explicit index `pairs` (one pair per two
    independent structures) and display `labels`, so unrelated structures are never
    compared across pairs; the correspondence, fit-range and superposition logic is
    the same."""
    if len(copies) < 2:
        raise InputError("noise floor needs at least two copies of the same chain")
    pooled: list[float] = []
    per_position_max: dict[int, float] = {}
    per_position_all: dict[int, float] = {}
    pair_summaries: list[dict[str, Any]] = []
    index_pairs = (list(pairs) if pairs is not None else
                   [(i, j) for i in range(len(copies)) for j in range(i + 1, len(copies))])
    names = list(labels) if labels is not None else [f"{copy['chain']}" for copy in copies]
    for i, j in index_pairs:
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
        pair_summaries.append({
            "copies": [names[i], names[j]],
            "n": int(array.size),
            "rmsd_A": round(float(np.sqrt(np.mean(array ** 2))), 6),
            "p99_A": round(float(np.percentile(array, NOISE_THRESHOLD_PERCENTILE)), 6),
            "max_A": round(float(array.max()), 6),
        })
    pooled_array = np.asarray(pooled)
    argmax_index = int(pooled_array.argmax())
    summary = {
        "source_pairs": [pair["copies"] for pair in pair_summaries],
        "pairs": pair_summaries,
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
    reference_pairs: Sequence[Sequence[tuple[str | Path, str]]] = (),
    terminus_window: int = DEFAULT_TERMINUS_WINDOW,
) -> dict[str, Any]:
    """Per-residue cross-structure CA deviation with substitution flagging, an
    optional (multi-range) domain-restricted superposition, and a multi-copy noise
    floor applied either as one global threshold or per position. The floor can come
    from same-crystal copies (`noise_copies`), from pairs of independent structures
    of the same state (`reference_pairs`, a cross-crystal floor), or from both."""
    if floor_mode not in FLOOR_MODES:
        raise InputError(f"floor mode must be one of {', '.join(FLOOR_MODES)}, got {floor_mode!r}")
    if floor_mode == "per-position" and not noise_copies and not reference_pairs:
        raise InputError("per-position floor mode requires at least two noise copies or a reference pair")
    if isinstance(terminus_window, bool) or not isinstance(terminus_window, (int, np.integer)) or terminus_window < 0:
        raise InputError(f"terminus window must be a non-negative integer, got {terminus_window!r}")
    terminus_window = int(terminus_window)
    reference_pairs = [tuple(pair) for pair in reference_pairs]
    for pair in reference_pairs:
        if len(pair) != 2:
            raise InputError("a reference pair needs exactly two structures")
        first, second = (Path(member[0]) for member in pair)
        if first.resolve() == second.resolve() or (first.exists() and second.exists() and sha256(first) == sha256(second)):
            raise InputError(
                "a reference pair must be two different structure files; copies inside one file are "
                "same-crystal noise copies (--noise-copy), not an independent cross-crystal reference")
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
    reference_floor = None
    sources: list[tuple[str, dict[str, Any], dict[int, float]]] = []
    if noise_copies:
        copies = [_load_chain(Path(path), chain) for path, chain in noise_copies]
        noise, noise_positions = _noise_floor(copies, cleaned_reference, domain)
        noise["floor_type"] = "same_crystal"
        sources.append(("same_crystal", noise, noise_positions))
    if reference_pairs:
        flat, labels, index_pairs, inputs = [], [], [], []
        for pair in reference_pairs:
            index_pairs.append((len(flat), len(flat) + 1))
            for path, chain in pair:
                flat.append(_load_chain(Path(path), chain))
                labels.append(f"{Path(path).name}:{chain}")
                inputs.append({"structure": Path(path).name, "chain": chain, "sha256": sha256(Path(path))})
        reference_floor, reference_positions = _noise_floor(
            flat, cleaned_reference, domain, pairs=index_pairs, labels=labels)
        reference_floor["floor_type"] = "cross_crystal"
        reference_floor["inputs"] = inputs
        sources.append(("cross_crystal", reference_floor, reference_positions))

    def strongest(candidates):
        """Largest value, ties going to the cross-crystal floor (the stricter reference)."""
        value, floor_type = max(candidates, key=lambda c: (c[0], c[1] == "cross_crystal"))
        return value, floor_type

    # Combining floors. When both a same-crystal floor and a cross-crystal reference
    # floor are given, every floor quantity (the global p99, the RMSD lower bound,
    # and the per-position value) takes the LARGER of the two. Same-crystal copies
    # share buffer, lattice and dataset, so they understate the variance between
    # independent crystals; the cross-crystal pair, conversely, can be tighter at a
    # position by chance. The larger value never makes the combination less strict
    # than either floor alone. Pooling the deviations instead would dilute the
    # independent-crystal values with the small same-crystal ones.
    #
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
    have_floor = bool(sources)
    global_p99, global_source = (strongest([(item["p99_A"], kind) for kind, item, _ in sources])
                                 if have_floor else (None, None))
    lower_bound, lower_bound_source = (strongest([(item["rmsd_A"], kind) for kind, item, _ in sources])
                                       if have_floor else (None, None))

    # Terminus / chain-break filter. A residue within `terminus_window` observed
    # residues of a free end (chain terminus, or either side of a gap or cleavage
    # break) in the query or the comparison structure is not interpretable as a
    # conformational difference: a free end has no neighbour on one side, so its CA is
    # poorly restrained and its position is dominated by the end itself. It is
    # recorded with a reason, never silently dropped, and the deviation is kept.
    query_segments = _chain_segments(query, profile["query_map"])
    against_segments = _chain_segments(against, profile["against_map"])
    query_ends = _end_proximity(query_segments, terminus_window)
    against_ends = _end_proximity(against_segments, terminus_window)

    rows = profile["rows"]
    fallback_rows = 0
    end_flagged = 0
    for row in rows:
        position = row["uniprot_position"]
        end_codes = [f"near_{kind}_{side}"
                     for kind in ("terminus", "chain_break")
                     for side, ends in (("query", query_ends), ("against", against_ends))
                     if kind in ends.get(position, ())]
        if end_codes:
            end_flagged += 1
        reasons = ["substituted"] if row["substituted"] else []
        if not have_floor:
            row["noise_floor_position_A"] = None
            row["noise_floor_threshold_A"] = None
            row["noise_floor_basis"] = None
            row["noise_floor_source"] = None
            row["noise_floor_same_crystal_A"] = None
            row["noise_floor_cross_crystal_A"] = None
            row["above_noise_floor"] = None
            row["interpretable"] = False if end_codes else None
        else:
            raw_by_type = {kind: (round(values[position], 6) if position in values else None)
                           for kind, _item, values in sources}
            present = [(value, kind) for kind, value in raw_by_type.items() if value is not None]
            raw = max(value for value, _kind in present) if present else None
            if floor_mode == "global":
                threshold, basis, source = global_p99, "global_p99", global_source
            elif not present:
                threshold, basis, source = global_p99, "global_p99_fallback", global_source
                fallback_rows += 1
            else:
                threshold, source = strongest(present + [(item["rmsd_A"], kind) for kind, item, _ in sources])
                basis = "per_position"
            above = row["ca_deviation_A"] > threshold
            row["noise_floor_position_A"] = raw
            row["noise_floor_threshold_A"] = threshold
            row["noise_floor_basis"] = basis
            row["noise_floor_source"] = source
            row["noise_floor_same_crystal_A"] = raw_by_type.get("same_crystal")
            row["noise_floor_cross_crystal_A"] = raw_by_type.get("cross_crystal")
            row["above_noise_floor"] = above
            row["interpretable"] = bool(above and not row["substituted"] and not end_codes)
            if not above:
                reasons.append("below_noise_floor")
        reasons.extend(end_codes)
        row["interpretability_reason"] = ";".join(reasons) if reasons else None
    floor_types = [kind for kind, _item, _values in sources]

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
    for number, pair in enumerate(reference_pairs, start=1):
        for member, (path, _chain) in enumerate(pair, start=1):
            input_sha256[f"reference_pair_{number}_{member}"] = sha256(Path(path))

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
        "reference_floor": reference_floor,
        "floor_policy": {
            "mode": floor_mode,
            "applied": have_floor,
            "rule": (None if not have_floor else
                     ("global p99 of the pooled copy-to-copy deviation, applied to every residue"
                      if floor_mode == "global" else
                      "max(per-position copy-to-copy deviation, floor RMSD); global p99 where a position has no copy value")
                     if len(floor_types) == 1 else
                     ("larger of the same-crystal and cross-crystal global p99, applied to every residue"
                      if floor_mode == "global" else
                      "largest of the per-position same-crystal and cross-crystal copy-to-copy deviations and the larger floor RMSD; "
                      "larger global p99 where neither floor has a value")),
            "floor_types": floor_types,
            "combination": ("none" if not have_floor else "single_floor" if len(floor_types) == 1 else "larger_of_floors"),
            "global_p99_A": global_p99,
            "global_p99_source": global_source,
            "lower_bound_A": lower_bound if floor_mode == "per-position" else None,
            "lower_bound_basis": "floor_rmsd" if floor_mode == "per-position" else None,
            "lower_bound_source": lower_bound_source if floor_mode == "per-position" else None,
            "fallback_threshold_A": global_p99 if floor_mode == "per-position" else None,
            "positions_without_floor_value": fallback_rows,
            "statistics_positions": (None if not have_floor else
                                     "superposition_ranges" if domain else "all_shared_ca"),
            "per_position_values_cover": (None if not have_floor else "all_positions_shared_by_a_copy_pair"),
        },
        "terminus_filter": {
            "window_residues": terminus_window,
            "enabled": terminus_window > 0,
            "chain_break_ca_distance_A": CHAIN_BREAK_CA_DISTANCE_A,
            "rule": ("the last N observed residues at every free end (chain terminus, and both sides of a gap, "
                     "cleavage break or non-bonded neighbour) in the query or the comparison structure are not "
                     "interpretable; the deviation is kept and the reason recorded"),
            "query_segments": [[segment[0], segment[-1]] for segment in query_segments],
            "against_segments": [[segment[0], segment[-1]] for segment in against_segments],
            "positions_affected": end_flagged,
        },
        "interpretation_threshold_A": global_p99 if floor_mode == "global" else None,
        "per_residue": rows,
        "top_deviations": ranked,
        "limitations": [
            "Per-residue CA deviation describes backbone displacement, not mechanism.",
            "Substituted positions are flagged and excluded from mechanistic interpretation by default.",
            ("Deviations at or below the multi-copy noise floor are reported as not interpretable."
             if have_floor else
             "No noise floor was supplied; deviations are reported without an interpretability threshold."),
            "Residue correspondence is by sequence alignment; sequence variants and modified residues are reported, not hidden.",
            *(["Per-position floors come from few copies: a position whose copies agree by chance is held to at least the floor RMSD, "
               "and a position no copy pair shares falls back to the global p99."] if floor_mode == "per-position" else []),
            *(["A same-crystal floor understates the variance between independent crystals; a cross-crystal reference floor "
               "is limited by the two structures chosen and by their resolution and refinement."] if reference_floor is not None else []),
            *([f"Residues within {terminus_window} observed residue(s) of a chain terminus or chain break are not interpretable; "
               "their deviation is reported with a reason, and genuine motion at a cleavage or activation site is not "
               "separable from end effects."] if terminus_window > 0 else []),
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
                  "noise_floor_position_A", "noise_floor_threshold_A", "noise_floor_basis",
                  "noise_floor_source", "noise_floor_same_crystal_A", "noise_floor_cross_crystal_A",
                  "interpretability_reason"]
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
                       "reference_floor_pairs": document["reference_floor"]["source_pairs"] if document["reference_floor"] else [],
                       "reference_floor_inputs": document["reference_floor"]["inputs"] if document["reference_floor"] else [],
                       "terminus_filter": document["terminus_filter"],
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
