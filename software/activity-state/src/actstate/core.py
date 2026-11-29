"""Does the available evidence support this protein being in a working state?

Five signals are computed and **reported separately**. They are never summed,
averaged, or collapsed into a single score — the same rule `sf_csa` follows for
structural versus sequence similarity, and for the same reason: the signals
answer different questions, fail in different ways, and a reader who is told only
the total cannot tell which one carried it.

The label vocabulary is closed. Six values, and no free text is ever promoted
into one:

    active_state_supported     every signal that could be evaluated is
                               consistent with a working state, on experimental
                               coordinates, and none is unavailable. Note the
                               exact claim: a signal may be `unevaluated`
                               (the question does not arise for this entry —
                               no declared cofactor, or a single annotated
                               position with no geometry to check) and the
                               label still stands. It is not a guarantee that
                               all five signals fired.
    probable_active            residues intact, but a signal that would be needed
                               to say more is unavailable or predicted
    apo_but_competent          the site is intact and unoccupied; a cofactor the
                               entry declares is not present in the coordinates
    inactive_conformation      residues present but not mutually positioned as a
                               site
    active_site_disrupted      an annotated catalytic position does not hold the
                               residue expected there. Requires a
                               position-specific expectation: see rule 4
    indeterminate              not enough is annotated to make any claim

Three rules constrain what may be concluded:

1. **No annotated active site means `indeterminate`, never `inactive`.** Absence
   of annotation is not evidence of absence of function; most proteins in a
   proteome have no ACT_SITE line and are not thereby pseudoenzymes.
2. **A predicted model alone can never yield `active_state_supported`.** A
   predictor reproduces the fold it was trained to reproduce; it is not an
   observation of a functional state.
3. **An unavailable signal is recorded as unavailable.** It never becomes a
   neutral or favourable value, and it never silently drops out of the summary.
4. **`active_site_disrupted` requires a position-specific expected residue.**
   Membership in a broad residue set is not a chemistry test for a position.
   Without an expectation for the position -- supplied per accession from an
   experimentally validated ortholog -- a residue outside
   `CATALYTICALLY_COMPETENT` is reported as contradicting evidence and caps the
   label at `indeterminate`. The observation is kept in the signal and named in
   the rationale; the claim is not made.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Mapping, Sequence

from .features import FeatureSet, parse_cofactors, parse_features
from .structure import Residue, Structure, pairwise_distances

# Residues that can participate in catalysis — nucleophiles, acid/base pairs,
# metal ligands, and the two that act through backbone geometry. A position
# annotated ACT_SITE holding anything outside this set is *consistent with* a
# degraded site, which is what pseudoenzymes look like.
#
# It is not a test for one. The set covers 13 of the 20 amino acids and knows
# nothing about the role the position plays, so it cannot separate a real
# substitution from a sequence numbered against a different entry, and it is
# blind to the commoner degradations that stay inside it (catalytic Cys to Ser,
# His to Asn). Rule 4: it may cap a claim, and it may not make one.
CATALYTICALLY_COMPETENT = frozenset("DEHCKRSTYNQGW")

# For validating a curator-supplied expectation. A residue outside this is not
# an amino acid and the entry is rejected rather than compared.
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Residue names that molecular-dynamics tools write for a protonation or
# disulfide state. Used only to compare identity with the reference sequence.
PROTONATION_STATE_NAMES = {
    "HID": "H", "HIE": "H", "HIP": "H", "HSD": "H", "HSE": "H", "HSP": "H",
    "CYX": "C", "CYM": "C", "ASH": "D", "GLH": "E", "LYN": "K",
}

# Ions that the structure reader files with crystallisation additives, and the
# cofactor names under which an annotation may declare them. Keys are component
# identifiers. Presence of one says nothing about whether it fills the site.
BUFFER_LISTED_IONS = {
    "NA": ("na(+)", "na+", "sodium", "sodium(1+)"),
    "K": ("k(+)", "k+", "potassium", "potassium(1+)"),
    "CL": ("cl(-)", "cl-", "chloride"),
}

# What a user may declare about where coordinates came from.
DECLARED_PROVENANCE = ("experimental", "predicted")

NO_PROVENANCE_NOTE = (
    "no coordinate provenance was declared; predicted-model status was read from the "
    "header and file name only"
)

# Upper bound on the separation of two residues that belong to one active site.
# Generous on purpose: catalytic residues are typically within ~10 A, and the
# question here is whether they are clustered at all, not how tightly.
SITE_CLUSTER_MAX_ANGSTROM = 16.0

LABELS = (
    "active_state_supported",
    "probable_active",
    "apo_but_competent",
    "inactive_conformation",
    "active_site_disrupted",
    "indeterminate",
)

# What a signal can say about itself.
SIGNAL_STATES = ("supported", "contradicted", "unevaluated", "unavailable",
                 "unevaluable")


@dataclass(frozen=True)
class Signal:
    """One line of evidence, with its own state and its own reason."""

    name: str
    state: str
    detail: str
    values: Mapping[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if self.state not in SIGNAL_STATES:
            raise ValueError(f"unknown signal state: {self.state}")
        if not self.detail:
            raise ValueError(f"signal {self.name} must explain itself")

    @property
    def informative(self) -> bool:
        return self.state in ("supported", "contradicted")


@dataclass(frozen=True)
class ProteinRecord:
    """One protein's annotation, as read from a UniProt-style export."""

    accession: str
    sequence: str = ""
    act_site_raw: str = ""
    binding_raw: str = ""
    site_raw: str = ""
    cofactor_raw: str = ""
    ec_number: str = ""
    interpro: str = ""
    pfam: str = ""
    protein_name: str = ""
    # "experimental", "predicted", "" (asked for and left blank) or None (never asked).
    coordinate_provenance: str | None = None

    def features(self) -> FeatureSet:
        joined = "; ".join(p for p in (self.act_site_raw, self.binding_raw, self.site_raw) if p)
        return parse_features(joined)

    def declared_cofactors(self) -> tuple[str, ...]:
        return parse_cofactors(self.cofactor_raw)


@dataclass(frozen=True)
class ActivityAssessment:
    """The result for one protein: a label, and the signals that produced it."""

    accession: str
    label: str
    signals: Sequence[Signal]
    catalytic_positions: Sequence[int] = ()
    declared_cofactors: Sequence[str] = ()
    unparsed_features: Sequence[str] = ()
    rationale: str = ""
    # Only set when there is something to say about declared provenance.
    coordinate_provenance: Mapping[str, object] | None = None

    def __post_init__(self) -> None:
        if self.label not in LABELS:
            raise ValueError(f"label outside the closed vocabulary: {self.label}")

    def signal(self, name: str) -> Signal | None:
        return next((s for s in self.signals if s.name == name), None)


# -- the five signals -----------------------------------------------------


def normalize_expected_residues(
    expected: object, positions: Sequence[int]
) -> tuple[dict[int, str], list[str]]:
    """Split a curator-supplied expectation into what is usable and what is not.

    An expectation is the only thing that can license `active_site_disrupted`,
    so an entry that cannot be checked is rejected and named rather than
    quietly ignored -- a curator who mistypes a position should see that their
    entry did nothing, not read a label that was decided without it.

    Rejected: a position that carries no ACT_SITE annotation (there is nothing
    to compare it against), and anything that is not a single standard
    one-letter residue code. Returns (usable, rejected descriptions); never
    raises, because `assess` is total and validation belongs at the IO boundary.
    """
    usable: dict[int, str] = {}
    rejected: list[str] = []
    if not isinstance(expected, Mapping):
        if expected is not None:
            rejected.append(f"expected_residues is not a mapping: {type(expected).__name__}")
        return usable, rejected

    annotated = set(positions)
    for key, value in expected.items():
        try:
            position = int(key)
        except (TypeError, ValueError):
            rejected.append(f"{key!r} is not a position")
            continue
        if position not in annotated:
            rejected.append(f"{position} carries no ACT_SITE annotation in this entry")
            continue
        if not isinstance(value, str) or value.upper() not in STANDARD_AMINO_ACIDS:
            rejected.append(f"{position}: {value!r} is not a standard one-letter residue code")
            continue
        usable[position] = value.upper()
    return usable, sorted(rejected)


def completeness_signal(
    record: ProteinRecord,
    features: FeatureSet,
    *,
    expected_residues: object = None,
) -> Signal:
    """Are the annotated catalytic positions present, and can they do chemistry?

    `expected_residues` maps an annotated position to the residue an
    experimentally validated ortholog carries there. It is the only evidence
    that can establish disruption (rule 4), and it is keyword-only and explicit
    for the same reason `sf_csa.classify_hit` takes `rbh` that way: a field read
    out of a record the caller also controls is not provenance.
    """
    positions = features.catalytic_positions()
    if not positions:
        return Signal(
            "completeness",
            "unevaluated",
            "no ACT_SITE annotation for this entry, so site integrity cannot be assessed",
        )
    if not record.sequence:
        return Signal(
            "completeness",
            "unavailable",
            f"{len(positions)} catalytic position(s) annotated but no sequence was supplied",
            {"catalytic_positions": list(positions)},
        )

    length = len(record.sequence)
    out_of_range = [p for p in positions if p < 1 or p > length]
    if out_of_range:
        return Signal(
            "completeness",
            "unavailable",
            (
                f"annotated position(s) {out_of_range} fall outside the supplied sequence "
                f"of length {length}; the sequence and the annotation are not the same entry"
            ),
            {"out_of_range": out_of_range, "sequence_length": length},
        )

    observed = {p: record.sequence[p - 1].upper() for p in positions}
    expected, rejected = normalize_expected_residues(expected_residues, positions)
    experimental = sum(1 for f in features.catalytic if f.experimentally_evidenced)
    common = {
        "observed": {str(p): aa for p, aa in observed.items()},
        "expected": {str(p): aa for p, aa in sorted(expected.items())},
        "rejected_expectations": rejected,
        "experimentally_evidenced": experimental,
    }

    # Position-specific first, and decisive. This is the only comparison that
    # knows what the position is supposed to hold, so it is the only one that
    # can establish disruption -- including the substitutions the competence set
    # cannot see, which are the commoner ones.
    mismatched = {p: aa for p, aa in observed.items() if p in expected and aa != expected[p]}
    if mismatched:
        return Signal(
            "completeness",
            "contradicted",
            (
                "annotated catalytic position(s) do not hold the residue an experimentally "
                "validated reference carries there: "
                + ", ".join(
                    f"position {p} observed {aa}, expected {expected[p]}"
                    for p, aa in sorted(mismatched.items())
                )
            ),
            {**common, "basis": "position_specific_expected_residue",
             "mismatched": {str(p): aa for p, aa in mismatched.items()}},
        )

    # A position whose expectation matches is settled, whatever the competence
    # set thinks of that residue: the reference is the authority on its own site.
    degraded = {
        p: aa for p, aa in observed.items()
        if p not in expected and aa not in CATALYTICALLY_COMPETENT
    }
    if degraded:
        return Signal(
            "completeness",
            "contradicted",
            (
                "annotated catalytic position(s) hold residues that cannot perform "
                "chemistry: "
                + ", ".join(f"{p}{aa}" for p, aa in sorted(degraded.items()))
                + ". No expected residue was supplied for "
                + ", ".join(str(p) for p in sorted(degraded))
                + ", so this observation cannot establish that the site is disrupted"
            ),
            {**common, "basis": "generic_competence_set",
             "degraded": {str(p): aa for p, aa in degraded.items()}},
        )

    confirmed = len(expected)
    return Signal(
        "completeness",
        "supported",
        (
            f"all {len(positions)} annotated catalytic position(s) hold competent residues "
            f"({', '.join(f'{p}{aa}' for p, aa in sorted(observed.items()))}); "
            + (
                f"{confirmed} match an expected residue from a validated reference; "
                if confirmed
                else "no expected residues were supplied, so this is compatibility with a "
                     "broad competence set rather than position-specific confirmation; "
            )
            + f"{experimental} of {len(features.catalytic)} annotation(s) carry experimental evidence"
        ),
        {
            **common,
            "basis": (
                "position_specific_expected_residue" if confirmed else "generic_competence_set"
            ),
            "position_specific_confirmed": confirmed,
        },
    )


def _identity_letter(residue: Residue) -> str:
    return PROTONATION_STATE_NAMES.get(residue.name.upper(), residue.one_letter)


def _identity_mismatches(
    positions: Sequence[int], residues: Mapping[int, Residue], sequence: str
) -> dict[int, Residue]:
    """Declared positions where the coordinates hold a different residue.

    The numbering of a coordinate file is not guaranteed to be the numbering of
    the annotation: mature chains, constructs and homologues are all commonly
    renumbered. A position that is out of range of the sequence is left to the
    completeness signal, which already reports it.
    """
    return {
        p: residues[p]
        for p in positions
        if p in residues
        and 1 <= p <= len(sequence)
        and _identity_letter(residues[p]) != sequence[p - 1].upper()
    }


def _mismatch_signal(
    mismatched: Mapping[int, Residue], sequence: str, values: Mapping[str, object]
) -> Signal:
    found = ", ".join(
        f"position {p} is {sequence[p - 1].upper()} in the reference sequence and "
        f"{r.name} in the coordinates"
        for p, r in sorted(mismatched.items())
    )
    return Signal(
        "geometry",
        "unevaluable",
        (
            f"numbering or identity mismatch: {found}. The file may be numbered "
            "differently from the reference, be a variant or be another protein, so "
            "site geometry is not evaluated"
        ),
        {
            **values,
            "identity_mismatch": {
                str(p): {"reference": sequence[p - 1].upper(), "coordinates": r.name}
                for p, r in sorted(mismatched.items())
            },
        },
    )


def _single_position_check(
    position: int, structure: Structure, chain: str | None, sequence: str
) -> Signal | None:
    """One position has no geometry, but its identity can still be wrong."""
    if not 1 <= position <= len(sequence):
        return None
    chains = [chain] if chain is not None else list(structure.chains())
    found = [
        residue
        for residue in (structure.by_seq_id(c).get(position) for c in chains)
        if residue is not None
    ]
    values = {"catalytic_positions": [position]}
    if not found:
        codes = structure.insertion_codes(position, chain)
        return Signal(
            "geometry",
            "unevaluable",
            (
                f"numbering or identity mismatch: the coordinates hold no residue at the "
                f"declared position {position}"
                + (
                    f", only insertion code(s) {', '.join(f'{position}{c}' for c in codes)}"
                    if codes
                    else ""
                )
            ),
            values,
        )
    if any(_identity_letter(r) == sequence[position - 1].upper() for r in found):
        return None
    return _mismatch_signal({position: found[0]}, sequence, values)


def geometry_signal(
    features: FeatureSet,
    structure: Structure | None,
    *,
    chain: str | None = None,
    max_separation: float = SITE_CLUSTER_MAX_ANGSTROM,
    sequence: str = "",
) -> Signal:
    """Are the catalytic residues mutually positioned as one site?"""
    positions = features.catalytic_positions()
    if not positions:
        return Signal("geometry", "unevaluated", "no catalytic positions to place")
    if structure is None:
        return Signal(
            "geometry",
            "unavailable",
            "no structure supplied, so active-site geometry was not evaluated",
        )
    if len(positions) < 2:
        if sequence:
            problem = _single_position_check(positions[0], structure, chain, sequence)
            if problem is not None:
                return problem
        return Signal(
            "geometry",
            "unevaluated",
            "a single catalytic position has no geometry to check against itself",
            {"catalytic_positions": list(positions)},
        )

    # A structure with several chains carrying the same annotated positions is
    # ambiguous, and `by_seq_id` keys on seq_id alone: without a chain, one
    # chain's residues silently overwrite another's and the geometry below would
    # describe whichever chain was parsed last. Say so instead of guessing.
    if chain is None:
        carrying = sorted(
            {
                r.chain
                for r in structure.residues
                if r.seq_id in set(positions) and not r.ins_code
            }
        )
        if len(carrying) > 1:
            return Signal(
                "geometry",
                "unavailable",
                (
                    f"catalytic positions appear in {len(carrying)} chains "
                    f"({', '.join(carrying)}) and no chain was selected; geometry "
                    "would be measured on an arbitrary one, so it was not evaluated"
                ),
                {"chains_carrying_catalytic_positions": carrying},
            )

    residues = structure.by_seq_id(chain)
    found = [residues[p] for p in positions if p in residues]
    missing = [p for p in positions if p not in residues]
    coverage = {
        "declared_set_coverage": {"declared": len(positions), "resolved": len(found)},
        "missing_from_structure": missing,
    }

    # Identity comes before coverage: a file numbered differently from the
    # annotation explains missing positions too, and measuring whatever happens
    # to carry those numbers would describe the wrong residues.
    mismatched = _identity_mismatches(positions, residues, sequence) if sequence else {}
    if mismatched:
        return _mismatch_signal(mismatched, sequence, coverage)

    inserted = {
        str(p): codes for p in missing if (codes := structure.insertion_codes(p, chain))
    }

    # A declared catalytic position with no density cannot be measured, and the
    # positions that *are* present will cluster perfectly well without it.
    # Measuring the remainder and returning a verdict answers a question nobody
    # asked -- whether the resolved subset is compact -- and on a protein whose
    # signature is a mobile catalytic loop that is usually unmodelled it scores a
    # site as better the less of that site was observed. Refuse instead, and say
    # how much of the declared set was actually seen.
    if missing:
        detail = (
            f"{len(found)} of {len(positions)} declared catalytic position(s) are "
            f"resolved in the coordinates (missing {missing}); site geometry is not "
            "evaluated over part of a declared set"
        )
        if inserted:
            detail += (
                f". Position(s) {', '.join(sorted(inserted, key=int))} exist only with an "
                "insertion code, which is not the same residue number"
            )
        return Signal(
            "geometry",
            "unevaluable",
            detail,
            {**coverage, "insertion_coded_only": inserted} if inserted else coverage,
        )

    pairs = pairwise_distances(found)
    widest = max(pairs, key=lambda item: item[2])
    max_distance = round(widest[2], 2)
    detail_positions = ", ".join(str(r.seq_id) for r in found)

    if max_distance > max_separation:
        return Signal(
            "geometry",
            "contradicted",
            (
                f"catalytic residues ({detail_positions}) are not clustered: widest separation "
                f"{max_distance} A between {widest[0].seq_id} and {widest[1].seq_id}, "
                f"above the {max_separation} A bound for one site"
            ),
            {"max_separation_angstrom": max_distance, **coverage},
        )
    return Signal(
        "geometry",
        "supported",
        (
            f"catalytic residues ({detail_positions}) form a cluster: widest separation "
            f"{max_distance} A across the complete declared set"
        ),
        {"max_separation_angstrom": max_distance, **coverage},
    )


def _declared_ions_present(
    declared: Sequence[str], structure: Structure
) -> dict[str, list[str]]:
    """Declared buffer-listed ions found in the file, by component identifier."""
    in_file = {h.name.upper() for h in structure.heteroatoms}
    found: dict[str, list[str]] = {}
    for name in declared:
        for component, aliases in BUFFER_LISTED_IONS.items():
            if component in in_file and name.strip().lower() in aliases:
                found.setdefault(component, []).append(name)
    return found


def occupancy_signal(record: ProteinRecord, structure: Structure | None) -> Signal:
    """Apo or holo: does the entry declare a cofactor, and is one present?"""
    declared = record.declared_cofactors()
    if structure is None:
        if declared:
            return Signal(
                "occupancy",
                "unavailable",
                f"entry declares cofactor(s) {list(declared)} but no structure was supplied",
                {"declared_cofactors": list(declared)},
            )
        return Signal("occupancy", "unevaluated", "no declared cofactor and no structure supplied")

    present = structure.candidate_cofactors()
    names = sorted({h.name for h in present})

    if not declared and not present:
        return Signal(
            "occupancy",
            "unevaluated",
            "no cofactor is declared and none is present; occupancy is not a question here",
        )
    if declared and not present:
        ions = _declared_ions_present(declared, structure)
        if ions:
            matched = {name for names in ions.values() for name in names}
            others = [name for name in declared if name not in matched]
            return Signal(
                "occupancy",
                "unavailable",
                (
                    f"declared ion present, occupancy not assessed: {sorted(ions)} in the "
                    "coordinates is also a common crystallisation additive, and neither "
                    "its role nor its distance to the site is checked"
                    + (
                        f"; no matching group was found for the other declared "
                        f"cofactor(s) {others}"
                        if others
                        else ""
                    )
                ),
                {"declared_cofactors": list(declared), "present": [],
                 "declared_ions_present": sorted(ions), "declared_not_found": others,
                 "identity_verified": False, "proximity_verified": False},
            )
        return Signal(
            "occupancy",
            "contradicted",
            (
                f"entry declares cofactor(s) {list(declared)} but the coordinates contain no "
                f"non-solvent heteroatom group; this is an apo structure"
            ),
            {"declared_cofactors": list(declared), "present": []},
        )
    if present and not declared:
        return Signal(
            "occupancy", "unevaluated",
            f"non-solvent groups {names} are observed, but no required cofactor identity is declared",
            {"declared_cofactors": [], "present": names, "identity_verified": False, "proximity_verified": False},
        )
    return Signal(
        "occupancy", "unavailable",
        f"declared cofactors {list(declared)} and observed groups {names} require exact component mapping and site proximity; presence alone is insufficient",
        {"declared_cofactors": list(declared), "present": names,
         "identity_verified": False, "proximity_verified": False,
         "missing_evidence": ["declared_component_identity", "declared_site_proximity"]},
    )


def conformation_signal(comparison: Mapping[str, object] | None) -> Signal:
    """How do these coordinates compare to references of known state?

    The comparison is produced by a structural aligner (Foldseek), which is an
    external runtime. When it has not been run the signal is `unavailable` — the
    fail-closed behaviour `shared/runtime-registry.yaml` mandates. It never
    becomes a neutral value that quietly stops mattering.
    """
    if not comparison:
        return Signal(
            "conformation",
            "unavailable",
            (
                "no reference-state comparison was supplied; a structural aligner and a "
                "curated set of references of known state are required to evaluate this"
            ),
        )
    reference = str(comparison.get("reference", "")).strip()
    state = str(comparison.get("state", "")).strip()
    if not reference or state not in ("active", "inactive"):
        return Signal(
            "conformation",
            "unavailable",
            (
                "reference comparison is present but does not name a reference and a state of "
                "'active' or 'inactive'; it cannot be interpreted"
            ),
            dict(comparison),
        )
    values = {"reference": reference, "reference_state": state}
    if "score" in comparison:
        values["score"] = comparison["score"]
    if state == "active":
        return Signal(
            "conformation",
            "supported",
            f"closest reference of known state is {reference}, which is an active-state structure",
            values,
        )
    return Signal(
        "conformation",
        "contradicted",
        f"closest reference of known state is {reference}, which is an inactive-state structure",
        values,
    )


def assembly_signal(fold_state: Mapping[str, object] | None) -> Signal:
    """Does the evidence describe the isolated fold or the working assembly?

    Composes with the platform's existing `fold_state` module rather than
    duplicating it: that module says *which* fold the evidence describes, this
    one asks whether that fold is competent.
    """
    if not fold_state:
        return Signal(
            "assembly",
            "unavailable",
            (
                "no fold_state record supplied; whether these coordinates describe the isolated "
                "monomer or the working assembly is undetermined"
            ),
        )
    state = str(fold_state.get("state", "")).strip()
    if state == "active_assembly":
        return Signal(
            "assembly",
            "supported",
            "fold_state reports the evidence describes the protein in its working assembly",
            dict(fold_state),
        )
    if state == "isolated_fold":
        return Signal(
            "assembly",
            "contradicted",
            (
                "fold_state reports the evidence describes the isolated monomer fold, not the "
                "assembly the protein works in"
            ),
            dict(fold_state),
        )
    return Signal(
        "assembly",
        "unavailable",
        f"fold_state record does not name a recognised state (got {state!r})",
        dict(fold_state),
    )


# -- combination ----------------------------------------------------------


def assign_label(signals: Sequence[Signal], *, structure: Structure | None) -> tuple[str, str]:
    """Choose one label from the closed vocabulary, and say why.

    Ordered by what each signal can rule out. A contradicted completeness signal
    is decisive on its own: if a catalytic position cannot do chemistry, nothing
    downstream can restore it. Whether it is decisive *for the strong label*
    depends on how it was established -- rule 4.
    """
    by_name = {s.name: s for s in signals}
    completeness = by_name["completeness"]
    geometry = by_name["geometry"]
    occupancy = by_name["occupancy"]
    conformation = by_name["conformation"]
    assembly = by_name["assembly"]

    if completeness.state == "contradicted":
        if completeness.values.get("basis") == "position_specific_expected_residue":
            return "active_site_disrupted", completeness.detail
        # Rule 4. The observation stands and is reported; the claim it would
        # have supported is not made. `indeterminate` rather than a positive
        # label: nothing here is favourable, and the branch returns immediately
        # so no downstream signal can lift it.
        degraded = ", ".join(sorted(completeness.values.get("degraded", {})))
        return (
            "indeterminate",
            (
                f"{completeness.detail}. Supply the expected residue for "
                f"{degraded} from an experimentally validated reference to reach "
                "active_site_disrupted"
            ),
        )

    if completeness.state == "unevaluated":
        # Rule 1: nothing annotated means nothing to conclude.
        return (
            "indeterminate",
            "no catalytic site is annotated for this entry, so no activity-state claim is made",
        )

    if completeness.state == "unavailable":
        return "indeterminate", completeness.detail

    # From here, completeness is supported.
    if geometry.state == "contradicted":
        return "inactive_conformation", geometry.detail

    if geometry.state == "unevaluable":
        # Part of the declared catalytic set has no density. `completeness` reads
        # the sequence and may report every catalytic residue present; "the site
        # is intact" is a claim about coordinates, and these coordinates cannot
        # carry it. Returned rather than collected as a cap, so no downstream
        # signal can lift it to a positive label.
        return "indeterminate", geometry.detail

    if conformation.state == "contradicted":
        return "inactive_conformation", conformation.detail

    if occupancy.state == "contradicted":
        return "apo_but_competent", occupancy.detail

    # Everything from here caps the claim at `probable_active` rather than
    # inverting it, and every reason for the cap is named in the rationale. They
    # are collected rather than returned one at a time: a rationale that names
    # only the first reason it hit reads as though the others were checked and
    # passed.
    reasons: list[str] = []

    if structure is not None and structure.is_predicted:
        # Rule 2: a prediction is not an observation of a functional state.
        # Collected rather than returned immediately: a predicted model whose
        # fold_state ALSO says isolated monomer has two reasons for the cap, and
        # returning here named only the first.
        reasons.append(
            "the coordinates are a predicted model"
            + (f" ({structure.source_note})" if structure.source_note else "")
            + ", which cannot on its own establish a functional state"
        )

    if assembly.state == "contradicted":
        # The evidence describes the isolated monomer, not the assembly the
        # protein works in. That is a limit on what was observed rather than a
        # finding about the protein, so it caps the claim instead of inverting
        # it: `inactive_conformation` would assert the monomer fold is a
        # non-functional pose, which fold_state does not say.
        reasons.append(assembly.detail)

    unavailable = sorted(s.name for s in signals if s.state == "unavailable")
    if unavailable:
        reasons.append(", ".join(unavailable) + " could not be evaluated")

    if reasons:
        return (
            "probable_active",
            (
                "the site is intact, but "
                + "; and ".join(reasons)
                + ", so a working state is not established"
            ),
        )

    return (
        "active_state_supported",
        "every evaluated signal is consistent with a working state on experimental coordinates",
    )


def apply_declared_provenance(
    structure: Structure | None, declared: str | None
) -> tuple[Structure | None, dict[str, object] | None]:
    """Prefer what the user declared over what the header or file name suggests.

    Returns the structure to assess and what to record about it. With nothing
    asked (`declared` is None) nothing changes and nothing is recorded here.
    """
    if structure is None or declared is None:
        return structure, None
    hint = structure.source_note if structure.is_predicted else ""
    word = declared.strip().lower()
    if word not in DECLARED_PROVENANCE:
        return structure, {
            "declared": None, "detected_hint": hint or None, "note": NO_PROVENANCE_NOTE
        }
    predicted = word == "predicted"
    note = f"coordinates declared {word}"
    if hint and not predicted:
        note += f", although detection found a sign of prediction ({hint})"
    return (
        replace(
            structure,
            is_predicted=predicted,
            source_note="provenance declared predicted" if predicted else "",
        ),
        {"declared": word, "detected_hint": hint or None, "note": note},
    )


def assess(
    record: ProteinRecord,
    *,
    structure: Structure | None = None,
    chain: str | None = None,
    reference_comparison: Mapping[str, object] | None = None,
    fold_state: Mapping[str, object] | None = None,
    expected_residues: object = None,
    max_separation: float = SITE_CLUSTER_MAX_ANGSTROM,
) -> ActivityAssessment:
    """Assess one protein. Pure: no IO, no network, no paths."""
    features = record.features()
    structure, provenance = apply_declared_provenance(structure, record.coordinate_provenance)
    signals = (
        completeness_signal(record, features, expected_residues=expected_residues),
        geometry_signal(
            features, structure, chain=chain, max_separation=max_separation,
            sequence=record.sequence,
        ),
        occupancy_signal(record, structure),
        conformation_signal(reference_comparison),
        assembly_signal(fold_state),
    )
    label, rationale = assign_label(signals, structure=structure)
    if provenance and provenance["declared"] == "experimental" and provenance["detected_hint"]:
        rationale += f"; {provenance['note']}"
    # The strongest label rests on the coordinates being experimental. If nobody
    # said so, say that, because the header check can miss a predicted model.
    if label == "active_state_supported" and not (provenance and provenance["declared"]):
        rationale += f"; {NO_PROVENANCE_NOTE}"
        provenance = provenance or {
            "declared": None, "detected_hint": None, "note": NO_PROVENANCE_NOTE
        }
    return ActivityAssessment(
        accession=record.accession,
        label=label,
        signals=signals,
        catalytic_positions=features.catalytic_positions(),
        declared_cofactors=record.declared_cofactors(),
        unparsed_features=features.unparsed,
        rationale=rationale,
        coordinate_provenance=provenance,
    )
