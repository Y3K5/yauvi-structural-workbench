---
title: "YAUVI Structural Workbench: evidence-bounded, reproducible structural protein analysis"
tags:
  - Python
  - structural bioinformatics
  - protein structure
  - reproducibility
  - provenance
authors:
  - name: Yuvraj Patel
    orcid: 0009-0002-2276-7336
    affiliation: 1
affiliations:
  - name: Independent Researcher, Cincinnati, Ohio, United States
    index: 1
date: 6 December 2026
bibliography: paper.bib
---

# Summary

Researchers need several evidence types to interpret protein structures. YAUVI
Structural Workbench combines a local Python suite and browser interface that
answer six questions: coordinate identity and quality, membrane orientation,
conformational resemblance, functional-site context, assembly interfaces, and
structural or sequence relationships. A preparation command and a small-molecule
and simulation preparation track support these analyses. Each analysis is an
installable command-line package. The workbench validates typed configurations
and SHA-256 inputs, runs registered commands, and presents JSON and tabular
evidence in printable reports.

Evidence dimensions remain separate: unknown provenance stays unknown;
active-like resemblance is not biochemical activity; an annotated site is not
observed catalysis; and fold similarity does not transfer function. Missing
references, mappings, runtimes, and validation remain visible.

# Statement of need

Structural analyses span coordinate validation, residue numbering, sequence
annotations, conformations, assemblies, surface area, and similarity searches.
Author and label residue identities in PDBx/mmCIF are essential for tracing
measurements to sequence positions [@pdbxmmcif]. wwPDB and MolProbity provide
model-quality evidence [@gore; @molprobity], and Gemmi supports macromolecular
formats [@gemmi], but evidence often remains split across tools, with gaps easy
to misread.

YAUVI defines one reproducible case boundary while leaving calculations in
standalone packages. It serves structural biologists, bioinformaticians, and
trainees who need inspectable evidence and explicit claim limits. Deterministic
reports support method development, target characterization, and comparison of
experimental with predicted structures without generating wet-lab protocols.

# State of the field and build-versus-contribute justification

Existing tools provide stronger specialist calculations: Gemmi parses
coordinates [@gemmi], wwPDB and MolProbity validate models [@gore; @molprobity],
OPM/PPM positions membranes [@opm], and Foldseek and DIAMOND search structures
and sequences [@foldseek; @diamond]. YAUVI invokes or imports them through named
adapters, preserving scores, parameters, units, versions, and limitations.

Biotite integrates sequence and structure representations, database access, and
external applications [@biotite]; ProDy supports structural dynamics and
ensembles [@prody]. Both are foundations and alternatives. YAUVI's comparison is
architectural; no speed or accuracy advantage has been benchmarked.

YAUVI's contribution is a case and reporting contract shared across independent
workflows: exact input identity and residue mapping, provenance, fail-closed
preflight, separate evidence dimensions, deterministic reports, and claim
ceilings. The browser workbench makes these contracts accessible across engines.
This adds packaging and adapter maintenance.

# Software design

![Shared execution and provenance architecture. Four status dimensions remain separate.](figures/architecture.png){#fig:architecture width=100%}

The distribution installs fourteen command-line entry points. The `yauvi` case
store and `yauvi-fetch` source tool coordinate twelve analysis and preparation
packages: `structqc`, `memorient`, `state-atlas`, `site-context`, `actstate`,
`assembly-context`, `sf-csa`, `structprep`, `bio-orient`, `dockprep`,
`pose-evidence`, and `md-health`. The workbench stores input bytes
content-addressably and creates immutable run records. Browser actions and
command-line commands call the same case service, which keeps the interface from
becoming a second scientific implementation. Parameter edits preserve earlier
case revisions. Failed attempts remain inspectable and cannot satisfy a completed-run cache lookup. Reuse
requires matching input, source-code, parameter, and runtime identities,
together with intact output checksums. Task definitions declare each analysis's
question, inputs, outputs, and claim ceiling. A source finder links
input roles to official RCSB PDB [@rcsb], wwPDB validation [@gore], AlphaFold DB
[@alphafolddb], UniProt [@uniprot], SIFTS, M-CSA, the PDB Chemical Component
Dictionary [@pdbccd], ChEBI [@chebi], and OPM/PPM resources. Network access is
disabled by default. When explicitly enabled, only registered artifact types and
public identifiers can be acquired; cache acquisition and adoption into an
analysis are separate operations.

![Six structural evidence questions. StructQC binds identity, provenance and a SHA-256 before any analysis interprets the coordinates; the five analyses consume that manifest independently and their evidence is never combined.](figures/six-evidence-questions.png){#fig:questions width=100%}

StructQC establishes coordinate provenance and residue identity before composed
workflows. Modified chemical components are preserved separately from explicit
parent-residue sequence normalization; normalization does not imply identical
chemistry. SIFTS provides a reference resource for sequence-to-structure mapping
[@sifts]. MembraneOrient separates experimental beta-barrel and alpha-helical
helix-axis paths, with OPM/PPM retained as an external comparison standard
[@opm]. StateAtlas uses exact declared residue equivalences for the candidate
ABL-family Mark 1 scope, Kabsch superposition [@kabsch], RMSD/RMSF,
deterministic clustering, and two-sided experimental references. The StateAtlas
`per-residue` command adds C-alpha deviation at each shared reference
position. Correspondence comes from global sequence alignment, which resolves
offset numbering and modified residues such as CSD (an oxidised cysteine).
Positions whose residue identity differs are flagged and kept out of conformational interpretation. Superposition
may use one or more reference ranges. A noise floor comes from same-crystal
copies, from reference pairs of independent crystals of the same state, or from
both, in which case each threshold takes the larger value. The default applies one
pooled 99th percentile to every residue; an opt-in per-position mode
uses the larger of that position's copy deviation and the floor RMSD. Each
residue records `above_noise_floor` and `interpretable`; residues within two observed residues of
a chain terminus or chain break are not interpretable, with a reason. SiteContext and
ActState keep annotation, observed chemistry, and geometric competence separate.
Declared cofactors and observed non-solvent groups cannot establish occupancy
without exact component identity and site proximity; that evidence remains
unavailable where the current ActState reader cannot establish it. M-CSA
annotations support curated site interpretation and retain their evidence
boundaries [@mcsa]. AssemblyContext reports heavy-atom contacts, stoichiometry
evidence, and method-specific solvent accessible surface area, including named
FreeSASA calculations [@freesasa]. SF-CSA executes Foldseek [@foldseek] and
DIAMOND [@diamond] as separate structural and sequence legs against
checksum-pinned reference universes.

Three experimental or prototype commands extend the same contracts without
claiming qualification. `bio-orient` connects declared structural sides to their
represented surroundings and reports geometry and recorded evidence only;
functional reachability stays separately supported or unknown. `dockprep` builds
checksum-bound local docking jobs and runs optional AutoDock Vina [@vina],
Meeko, or HADDOCK3 [@haddock] legs, with runtime absence recorded as a named
blocked leg; its output is pose evidence, never affinity. `pose-evidence` imports
local poses and reports clusters, contacts, clashes, and geometry proxies, with
engine scores and units kept separate. `md-health` prepares immutable GROMACS
[@gromacs] pilot inputs and inspects early-failure signals.

Completed or scientifically incomplete runs emit `REPORT_DATA.json`, printable
`REPORT.html`, a deterministic `RAW_EVIDENCE.zip`, checksums, and the canonical
run manifest.

# Validation and research use

The suite uses synthetic offline fixtures, schema tests, fail-closed boundary
tests, transformation and ordering invariance tests, deterministic output
comparisons, controller security tests, and standalone package tests. On macOS
arm64 with Python 3.12, the offline suite runs 1,539 tests across 28 suites with
18 skipped and zero failures. The public continuous-integration workflow was
green on `main` on 2 December 2026, installing from source and running on macOS
and Ubuntu for Python 3.10, 3.11, 3.12, and 3.13, plus Ubuntu arm64, with a
cross-OS and cross-Python byte-for-byte determinism check. External scientific
qualification is separate from software correctness. Qualification v2 freezes
scope-specific strata, development and held-out splits, evidence requirements,
and numerical gates. Collection 2.11 adopts 94 of 110 records: 14 ABL state
records, 16 each for coordinate quality, functional-site context, assembly
interfaces, and SF-CSA, plus 16 beta-barrel membrane records. The alpha-helical
membrane stratum remains unadopted and non-blocking. Reference classifications
for ABL are informed by KinCore [@kincore]. Membrane orientation is research-only and non-blocking; its beta-barrel accuracy gate failed, so no accuracy claim is made.

SF-CSA's no-false-promotion bound is definitional, not scientific: it holds by
construction, and adoption certifies that panel's recall and evidence-separation
gates only.

A positive control tests whether `per-residue` detects a known conformational
change. Chymotrypsinogen A (PDB 2CGA) was compared with alpha-chymotrypsin (PDB
4CHA), superposed on a multi-range core excluding the activation regions, with a
cross-crystal floor from two independent active-enzyme crystal forms (2GCH, 1YPH)
pooled with two zymogen entries (2CGA, 7KTY). In default global mode, 11.7% of
239 positions are flagged above the floor: Ile16, Val17 and Gly19, all five
observed residues from 144 to 150, and seven of the eight from 186 to 193,
including the oxyanion-hole residues Met192 and Gly193. The catalytic triad (His57, Asp102,
Ser195) is not flagged. Ile16, Val17 and four residues of 145–150 lie at
cleavage breaks and are reported as not interpretable. The S1 pocket (216–223) is
only partly resolved (five of eight flagged), because the two zymogen crystals
disagree there by up to 2.8 A. With the same floors, the opt-in per-position mode
flags 29.3% of positions, including Ser195, so it is noisier with only two
reference structures.

![Historical qualification evidence. Counts describe curated panels and retain reference, experimental and unexecuted distinctions; they are not toolkit accuracy.](figures/qualification-history.png){#fig:qualification width=100%}

# Research impact statement

The public benchmark collection demonstrates workflows on curated cases; it is
not research impact by itself. A worked case on the author's research target,
the Arg-gingipain RgpB from *Porphyromonas gingivalis*, exercises the suite
end-to-end on public data. StructQC maps RCSB PDB 1CVR (mature RgpB, 2.0 A) and
the mature chain of 4IEF (pro plus mature RgpB, 2.3 A) to the B2RKU0 reference:
the two crystals cover 0.59 and 0.57 of the precursor at 0.99 and 0.98 identity.
StateAtlas Kabsch superposition over sequence-aligned C-alpha atoms gives
0.99 A between the free mature enzyme and
the propeptide-bound mature domain, so the propeptide does not grossly refold
the mature domain. structprep derives analysis-ready coordinates and
bio-orient records the His/Cys catalytic cleft, about 82% buried.
`per-residue` tests the catalytic cleft
directly: His440 and Cys473 deviate by 0.23–0.28 A between mature 1CVR and each
of the two mature-chain copies in 4IEF, below the same-crystal noise floor from
those two copies (RMSD 0.24 A, 99th percentile 0.88 A). Neither is above the
floor, consistent with the propeptide occluding a pre-formed site.


# Limitations

The workbench does not replace experimental validation, density inspection,
biochemical assays, native-surface measurements, or expert curation of
conformational references. Optional external executables and databases retain
their own licenses and must be acquired independently. Predicted models cannot
establish activity, assemblies may be context-dependent, solvent-accessible area
is method-specific, and sequence or structure similarity alone cannot transfer
mechanism.

# AI usage disclosure

OpenAI Codex and Anthropic Claude assisted with implementation, tests,
interface text, documentation, and manuscript drafting. AI-assisted output was
checked against the offline test suite, the continuous-integration determinism
check, and the Qualification v2 panels described above. The human author
reviewed the code, manuscript, and claims, and remains responsible for
originality, accuracy, licensing, and ethical and legal compliance. AI output
is not scientific evidence. The author will handle editor and reviewer
conversations without AI assistance, except translation where journal policy
permits.

Model use was recovered from local session logs that name this repository,
not reconstructed from memory. Between 25 August and 9 December 2026 they
record OpenAI `gpt-5.6-sol`, `gpt-6-astra`, `gpt-reserve`, `gpt-5.6-luna`,
`gpt-5.4-mini`, `gpt-6.2-sol`, `gpt-6.2-astra`, and `codex-auto-review`, and
Anthropic `claude-opus-5`, `claude-opus-5-5`, `claude-sonnet-5-5`, and
`claude-fable-5-2`. Earlier development preceded the public history (from 27
August 2026) and is not captured; logs record which models were invoked, not
how much any contributed, and no version was inferred where a record was absent.


# Conflicts of interest and funding

The author declares no competing interests. This work received no funding: no
grant, institutional, or commercial support was provided at any stage, and the
author conducted it as an independent researcher.

# Acknowledgements

The project depends on the maintainers and data curators of its open scientific
dependencies and public reference resources.

# References
