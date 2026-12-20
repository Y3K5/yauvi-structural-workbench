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
This adds packaging and adapter maintenance; reusable numerical or parsing
improvements should still go upstream.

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
together with intact output checksums. Task definitions declare the scientific
question, accepted artifact types, format validator, source assistance,
missing-evidence consequence, outputs, and claim ceiling. A source finder links
input roles to official RCSB PDB [@rcsb], wwPDB validation [@gore], AlphaFold DB
[@alphafolddb], UniProt [@uniprot], SIFTS, M-CSA, the PDB Chemical Component
Dictionary [@pdbccd], ChEBI [@chebi], and OPM/PPM resources. Network access is
disabled by default. When explicitly enabled, only registered artifact types and
public identifiers can be acquired; cache acquisition and adoption into an
analysis are separate operations.

`structprep` precedes these analyses where crystallographic coordinates carry
crystallisation additives, alternate locations, or assembly copies. It derives
new coordinates rather than editing in place, records what it removed and why,
and refuses to remove a component that contacts the polymer unless that
component is named explicitly, so a silent change to interface geometry is not
possible. It declares that its output is not ready for force-field work until a
step that states a force field and pH has run. It answers no scientific question
itself.

![Six structural evidence questions. StructQC binds identity, provenance and a SHA-256 before any analysis interprets the coordinates; the five analyses consume that manifest independently and their evidence is never combined.](figures/six-evidence-questions.png){#fig:questions width=100%}

StructQC establishes coordinate provenance and residue identity before composed
workflows. Modified chemical components are preserved separately from explicit
parent-residue sequence normalization; normalization does not imply identical
chemistry. SIFTS provides a reference resource for sequence-to-structure mapping
[@sifts]. MembraneOrient separates experimental beta-barrel and alpha-helical
helix-axis paths, with OPM/PPM retained as an external comparison standard
[@opm]. StateAtlas uses exact declared residue equivalences for the candidate
ABL-family Mark 1 scope, Kabsch superposition [@kabsch], RMSD/RMSF,
deterministic clustering, and two-sided experimental references. SiteContext and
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
[@gromacs] pilot inputs and inspects early-failure signals; it establishes no
equilibrium, convergence, force-field suitability, or biological validity.

Completed or scientifically incomplete runs emit `REPORT_DATA.json`, printable
`REPORT.html`, a deterministic `RAW_EVIDENCE.zip`, checksums, and the canonical
run manifest. Display rounding never modifies the underlying scientific values.

# Validation and research use

The suite uses synthetic offline fixtures, schema tests, fail-closed boundary
tests, transformation and ordering invariance tests, deterministic output
comparisons, controller security tests, and standalone package tests. On macOS
arm64 with Python 3.12, the offline suite runs 1,492 tests across 28 suites with
19 skipped and zero failures. The public continuous-integration workflow was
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

SF-CSA's no-false-promotion bound is labelled definitional, not scientific: its
analogy and unrelated strata are defined as different superfamily and the
classifier promotes only within a group, so the bound holds by construction.
Adoption certifies that panel's recall and evidence-separation gates only.

The reproduction checker validates panels independently and requires workflow coverage, source and protocol identities, exact case IDs, controls, and per-case results; missing or incompatible evidence blocks qualification.

![Historical qualification evidence. Counts describe curated panels and retain reference, experimental and unexecuted distinctions; they are not toolkit accuracy.](figures/qualification-history.png){#fig:qualification width=100%}

# Research impact statement

The public benchmark collection demonstrates workflows on curated cases; it is
not research impact by itself. A worked case on the author's research target,
the Arg-gingipain RgpB from *Porphyromonas gingivalis*, exercises the suite
end-to-end on public data. StructQC maps RCSB PDB 1CVR (mature RgpB, 2.0 A) and
the mature chain of 4IEF (pro plus mature RgpB, 2.3 A), and the AlphaFold model
of UniProt B2RKU0, to the B2RKU0 reference: the two crystals cover 0.59 and 0.57
of the precursor at 0.99 and 0.98 identity, and the model covers it fully at a
mean pLDDT of 90.4. StateAtlas Kabsch superposition over sequence-aligned
C-alpha atoms gives 0.99 A between the free mature enzyme and the
propeptide-bound mature domain, and 0.69 and 0.99 A between the model and the two
crystals, so the propeptide does not grossly refold the mature domain and the
model reproduces it. structprep derives analysis-ready coordinates and
bio-orient records the His/Cys catalytic cleft, about 82% buried. Inputs are
hash-locked and claim ceilings are explicit; the tools report whole-chain C-alpha
RMSD, not per-residue cleft deviation, which is stated as a limit. Whether this
constitutes documented developer research use for JOSS is an author decision.
JOSS also requires more than six months of active public development; independent
adoption is not a prerequisite.


# Limitations

The workbench does not replace experimental validation, density inspection,
biochemical assays, native-surface measurements, or expert curation of
conformational references. Optional external executables and databases retain
their own licenses and must be acquired independently. Predicted models cannot
establish activity, assemblies may be context-dependent, solvent-accessible area
is method-specific, and sequence or structure similarity alone cannot transfer
mechanism.

# AI usage disclosure

OpenAI Codex assisted with implementation, tests, interface text, documentation,
and manuscript drafting; Anthropic Claude assisted during earlier development.
AI-assisted output was not accepted on trust. Every analysis is covered by the
offline test suite above, which includes schema, fail-closed boundary, and
invariance tests, and by the public cross-platform continuous-integration
workflow and its byte-for-byte determinism check. Scientific behaviour is
further bounded by the Qualification v2 panels, whose adoption gates are recorded
against frozen evidence. The human author reviewed the code, manuscript, and
claims, and remains responsible for originality, accuracy, licensing, and ethical
and legal compliance. AI output is not treated as scientific evidence, and the
author will handle editor and reviewer conversations without AI assistance,
except translation where journal policy permits.

Model use was recovered from local session logs, not reconstructed from memory.
OpenAI `gpt-5.6-sol`, `gpt-6-astra`, `gpt-reserve`, `gpt-5.6-luna`, and
`gpt-5.4-mini`, and Anthropic `claude-opus-5`, appear across sessions between 25
August and 7 September 2026. Development preceded this repository's public history
(from 27 August 2026), so earlier assistance is not captured by a
repository-scoped search; session counts record which models were invoked, not
how much any contributed, and no version was inferred where a record was absent.


# Conflicts of interest and funding

The author declares no competing interests. This work received no funding: no
grant, institutional, or commercial support was provided at any stage, and the
author conducted it as an independent researcher.

# Acknowledgements

The project depends on the maintainers and data curators of its open scientific
dependencies and public reference resources. Those projects must be cited
independently when their methods or data are used.

# References
