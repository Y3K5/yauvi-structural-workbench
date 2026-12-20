# Changelog

All notable changes to YAUVI Structural Workbench are documented here.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project aims to follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

This log reconstructs the public history recorded in Git (191 commits spanning
2026-08-27 to 2026-12-02). Commit subjects do not use Conventional Commit
prefixes, so entries below are grouped by the nature of the recorded work rather
than by a machine-readable tag.

## [Unreleased]

### Added
- `THIRD_PARTY_NOTICES.md` recording the bundled 3Dmol.js browser component
  (BSD-3-Clause) and the runtime and optional dependency license inventory.
- `License :: OSI Approved :: Apache Software License` trove classifier in
  `pyproject.toml`.

### Changed
- Pinned the optional `md` extra to `MDAnalysis>=2.8` so the dependency resolves
  to an LGPL-3.0-or-later release rather than the GPL-3.0-or-later 2.6/2.7 line.

## [0.1.0] - Unreleased (development baseline; `pyproject` version `0.1.0.dev0`)

First public source baseline of the YAUVI Structural Biology Platform (Mark 1),
published 2026-08-27 and developed in the open through 2026-12-02.

### Added
- Fourteen command-line tools exposing the toolkit's workflows:
  `yauvi`, `yauvi-fetch`, `structqc`, `memorient`, `state-atlas`, `site-context`,
  `actstate`, `assembly-context`, `sf-csa`, `structprep`, `bio-orient`,
  `dockprep`, `pose-evidence`, and `md-health`.
- Fifteen installable packages under `software/*/src` (90 Python modules,
  excluding package `__init__` files; 106 `.py` files in total), covering
  structure QC, coordinate preparation, membrane orientation, conformational
  state comparison, functional-site context, activity state, assembly interface
  context, structure-function catalytic-site analysis, docking preparation,
  pose evidence, and molecular-dynamics health.
- Evidence-bounded execution model: fail-closed preflight, deterministic
  reports, per-run manifests, and recorded source locks so a reviewer can
  re-acquire identical checksummed inputs.
- Qualification harness executing StructQC strata (X-ray and AlphaFold) across
  multiple CI environments, with metric and fail-closed gates evaluated
  per stratum from executed evidence.
- Public evidence showcase and five human-use-case runs that reproduce
  byte-for-byte, plus reviewer quickstart materials.
- Community-health files (Code of Conduct, Contributing, Governance, Security,
  Support), issue and PR templates, and named CI steps.

### Changed
- Reworked CI into named reviewer suites and updated GitHub Actions runners.
- Moved qualification checks to verify composition and coverage offline from
  executed evidence, keeping artifact acquisition in the qualification workflow.

### Fixed
- Correctness hardening across the analysis tools so each reports only what it
  actually read and refuses to answer from guesses — including AssemblyContext
  reporting the model and atoms it read and missing residues, SiteContext no
  longer treating any copy as a cofactor and reading modified site residues,
  PoseEvidence and DockPrep no longer guessing chains, residues, models,
  elements, or water, and StructQC multichain guarding.
- Gave FreeSASA one-letter chain names so symmetry-built assemblies stop
  crashing in AssemblyContext.
- Stabilized cross-platform membrane-fit geometry on the Linux CI runner and
  replaced a knife-edge fixture test with a zone-labelling contract test.

[Unreleased]: https://github.com/Y3K5/yauvi-structural-workbench
