# Changes made while assembling this working Mark 1

These are the changes made while assembling this distribution from the private
development tree, recorded so the provenance of the published state is explicit.

## Unreleased

- StructQC shows a short chain end beside the rest of the chain when only a few chance letters would
  place it far away, and lists the far place too. It marks an end that looks like a tag as "or none",
  also where the file links it to another form of the sequence than the one given. No benchmark
  record, gate or expected value changes.

- StructQC gives no reference position to a fused partner whose letters only match when scattered over
  the reference. It shows both places where two fit equally well, marks leftover residues at a chain
  end, no longer overlooks a chemically changed first residue, and says when a file's sequence links
  are damaged. No benchmark record, gate or expected value changes.

- StructQC gives no reference position to residues that the file itself calls a tag, a linker, a
  cloning leftover or part of another protein, unless the reference contains them. Before, letters
  alone could place them anywhere. Qualification v2 moves to
  collection 2.13, which restates two cases, 2MZQ and 8SSN, without their tag residues. No gate,
  threshold, split or source changes.

- StructQC places a residue beside a missing stretch by the position labels in the file, or by
  its bonds. Before, a repeated letter could put it on the wrong side of the gap without a
  warning. A place that cannot be settled is now marked. No qualification record, threshold or
  collection version changes.

- StructQC refuses a validation report that names another PDB entry or declares another
  file checksum. Before, it imported the report of any protein without a word. Reports that
  cannot be confirmed are still imported, and now say so. No qualification record, threshold
  or collection version changes.

- StructQC no longer counts a modified residue inside a chain as a chain break, and it
  finds a gap beside a residue without its C or N atom. Qualification v2 moves to
  collection 2.12, which also restates the 2V7A record in the adopted manifest:
  collection 2.10 had restated it only in the draft. No gate or threshold changes. The
  paper figure keeps reading the 2.11 manifest, now kept as
  `evidence/preparation-2026-09-20/PANEL_MANIFEST_2.11.json`.

- Bio-Orient no longer counts crystal waters as solid neighbors. They made solvent
  areas too small and filled the graph with water entries. On 41 public structures
  the result now equals the earlier engine's result on the same files with the waters
  deleted. `KNOWN_COMPLEX_CHECK.md` was recorded before this change and includes 456
  waters; its object and relationship counts have not been rerun.

- AssemblyContext takes chain membership in mmCIF files from the file's own polymer
  labels, so a free amino acid is no longer read as part of a chain. This affects
  `--atom-scope polymer_only` and `--report-unresolved`; the default result was
  identical on 60 public structures. Software checks do not prove biology.

- Added experimental domain-aware MemOrient estimates for supplied PDB coordinates,
  with a CLI command, local Workbench workflow, membrane overlay, and residue-zone report.
  The workflow remains outside the Mark 1 scientific qualification scope.

- Added invented regressions for empty-folder case listings and QC run/input
  custody. Independent wheel admission now requires the bundled QC reference and
  StructQC typing marker. Existing public readers already ignore unwritten
  folders and both source files already have local bytes; no private Research
  layer, record migration, scientific-method change or new engine is included.

- Added read-only local capability inspection in the native Workbench. Structure
  QC uses the existing registry; two optional methods are explicitly unavailable
  in this distribution. Inspection performs no runtime probe, validation or job.
  Invented controls and the independent wheel asset guard cover the new view.

- Regenerated the CLI reference with Python 3.12 to match the reviewer CI
  interpreter. Contributor instructions now specify the same generation
  environment, preventing help-format differences from failing the reference
  check after regeneration on a newer Python.

- Organism Orient packaging now explicitly includes the existing fold bridge in
  both distributions. The independent wheel guard checks required viewer assets
  and package initializers. The launcher discovery test includes the three new
  membrane procedures, and the generated CLI guide covers their commands.
- The paper-figure job replays source revision
  `21398f9a788870190385ee87397e1e488b38d09b`, whose source hashes match the
  original figure records. Current-code checks remain separate. Figure pins,
  figures, provenance and original scientific records are unchanged. The three
  membrane procedures are listed as experimental and not qualified; frozen
  qualification panels/results are unchanged.

- Paper figures are rebuilt from `yauvi-structural-workbench/paper/figures/FIGURE_INPUTS.json`.
  `worked-example` and `ca2-coverage` cite structural-workbench run ids and the
  SHA-256 of the artifacts they plot. `--check` regenerates the synthetic
  StructQC run and the public CA2 runs (PDB 2POW and 4RN4) from repository
  inputs, then requires those pins. The run directories are not committed.
  `architecture` and `six-evidence-questions` are schematics and have no run
  id. `qualification-history` stays a historical receipt: the v2.11 manifest,
  the retained execution summary, and the public CI observation are not a store
  run. `evidence/implementation-evidence/2026-09-06/` is kept as the original
  worked-example receipt. PNG bytes may differ across FreeType builds, and the
  check then compares SVG and the extracted plotted data. The pins match Linux
  x86_64, CPython 3.12.3, and
  `yauvi-structural-workbench/docs/requirements-linux-x86_64-py312.txt`. See
  `yauvi-structural-workbench/docs/figures.md`.

- Added the experimental `bio_orient` workflow and standalone `yauvi-bio-orient`
  package. Declared patches retain exact coordinate, model, assembly, chain-copy
  and conformer identities, with contacts, solvent burial, compartment evidence
  and recorded states. Structural, orientational and functional availability
  remain separate.
- StructQC now reports local CCD-reference chirality checks across represented
  components. Missing chemistry remains unevaluated; discrepancies are review
  flags and do not repair coordinates or automatically block calculations.
- Added inner-membrane and organelle contexts with mapped compartment evidence.
  Viewers and exports retain unsigned placements and explicit predictions or
  conflicts. Patch, neighbor, component and atom selectors trace source records.
- These additions do not change frozen qualification panels or authorize a release.
- Updated the reviewer wheel allowlist, CLI reference generator and CI to include
  Bio-Orient. The dependency preflight recognizes engines owned by the bundled
  workbench, while still requiring external dependency metadata. Experimental
  workflow records remain separate from frozen qualification panels.
- The legacy showcase builder now explicitly projects its six recorded workflows;
  experimental additions cannot inherit benchmark results or break that builder.

- Added `structprep` as **infrastructure**, not a seventh analysis scope. It
  prepares coordinates for the existing workflows: drops solvent, cryoprotectant
  and buffer components by class, resolves alternate locations, flattens assembly
  copies onto unique chain ids, and writes a derivation record with the input and
  output SHA-256. It refuses to remove any classed component that lies within
  4 Å of the polymer, naming the override rather than guessing, so interface
  geometry cannot change silently.
- `structprep` is wired into the root distribution (console script, package
  discovery) and into `tools/run_structural_workbench_tests.py`. Its 11 tests
  pass against reference coordinates and skip cleanly without them: 3H8T is
  third-party RCSB data and is not redistributed here, so the suite reads
  `STRUCTPREP_TEST_STRUCTURES`. `core_workflows_required` stays at 6 and no
  release-blocking scope was added.
- Removed a hardcoded absolute path from the structprep tests. It named a home
  directory and an unrelated private case study, and would have published both.
- The README "verified working" figures still describe the nine-package build;
  they are marked as requiring re-execution rather than being edited in place.

## Boundary

- Assembled from the live tree, so this carries **Mark 1 identity and
  Qualification v2**. (The older `artifacts/joss-prepublic/` bundle predates
  both and was used only as a shape reference.)
- Excluded `apps/` and the loopback browser controller because they depend on
  private platform modules. `yauvi_platform.structural_workbench` has no sibling
  imports and ships alone.
- Excluded `benchmarks/qualification-v1/{sources,build}` — 12 MB of wwPDB, OPM,
  CATH, AlphaFold and M-CSA records. `benchmark-manifest.yaml` declares
  `ships_public_records: false`, and now that is true. The source lock ships so
  a reviewer can acquire the exact checksummed artifacts.
- Excluded build residue, caches, `_archive/`, `_quarantine/`, and the module
  directories outside the declared distribution.

## Pruning caught on the final audit

The first assembly pass copied `tools/` and `examples/` wholesale, which pulled
in material that does not belong in a publication candidate. Removed:

- `tools/` reduced from 50+ scripts to the 10 this distribution actually uses.
  The discarded set included legacy portal builders, `prepare_cloudflare_deploy.py`,
  `prepare_cloudflare_private_deploy.py`, and `yauvi_private_release.py`.
- Excluded private research examples unrelated to the six structural workflows.
  Only `examples/structural-portfolio/`, which the showcase builder needs, remains.
- Build residue: `build/`, `dist/` intermediates, `*.egg-info/`.

`tools/build_cli_reference.py` also embedded the generating user's home
directory, because `yauvi-fetch --help` prints a default cache path under `~`.
The generator now scrubs `$HOME` before writing, so the reference reads
`~/.cache/yauvi/sources`.

## Correctness

- **memorient remediation message named a package that does not exist.** It told
  users to `pip install 'membrane-orientor[compute]'`; the distribution is
  `memorient`. The lazy-import guard itself was already correct — the earlier
  review characterised this as "unrunnable standalone", which was too strong.
  The defect was the unusable instruction, now fixed.
- **Qualification v2 exit code was unconditional `return 1`.** It now returns 0
  only when the panel is composed, 1 otherwise. It still cannot report a scope as
  qualified, and `scientific_execution_performed` stays false.
- **`HUC-06/release/CHECKSUMS.json` listed 21 files where 6 exist.** Regenerated
  against the files actually present. The 6 retained digests showed **no drift**,
  confirming the manifest was over-listing pruned files rather than recording
  corrupted ones.
- **Wheel verifier failed on setuptools < 77.** It required the newer
  `.dist-info/licenses/` layout. It now accepts either layout.

## Claim integrity

- **"FreeSASA 2.1.3" removed from all five prose sites.** The qualification
  evidence records only the binary path and method, never a version; the `2.1.3`
  string came from an unrelated synthetic run's capability banner. That banner is
  a genuine recorded artifact and was left in place.
- **Test counts corrected to this distribution's real numbers.** `BASELINE.json`
  regenerated from an actual run: **495 passed, 6 deselected, 1 skipped**, 11
  suites, no `apps/yauvi/tests` entry. The stale 524 was updated in
  `JOSS_CHECKLIST.md` and `PREPUBLIC_AUDIT.md`.
- **The unbacked 471/10/5 cross-platform figure is no longer quoted as evidence.**
  No `TEST_RESULT.json` was ever committed and `RELEASE_STATUS.json` records both
  install matrices as not passed; the text now says so instead of citing counts.
- **`START_HERE.md` no longer reports only the favourable v1 result.** It now
  states the current gate: Qualification v2 is `blocked_panel_incomplete`, 0 of
  114 cases adopted.

## Packaging

- Removed `jsonschema` from the root dependencies — nothing in this distribution
  imports it.
- `memorient` `requires-python` raised from `>=3.9` to `>=3.10`, matching every
  sibling and the tested CI matrix.
- Added `LICENSE` to all nine module directories, so standalone wheels are no
  longer license-less.
- Filled the Apache-2.0 appendix placeholder: `Copyright 2026 Yuvraj Patel`.
- `CITATION.cff`: version aligned to `0.1.0.dev0`, affiliation added, and the
  dangling `repository-code` URL removed until a repository actually exists.

## Documentation

- **Added `docs/cli-reference.md`** — 43 documented subcommands across all nine
  CLIs, generated by the new `tools/build_cli_reference.py` from each parser's
  own `--help`, so it cannot drift. `--check` fails if it goes stale, and CI runs
  that check.
- **Replaced the GUI-only quickstart with a runnable CLI walkthrough.** Every
  command in it was executed and its stated outputs verified, including the
  determinism diff and the fail-closed exit `1`.
- **One install command everywhere:** `pip install -e ".[dev]"`. The broken
  `pip install -e "yauvi-structural-workbench[dev]"` is gone.
- `docs/reproducibility.md` no longer recommends bare `pytest`, which the
  project's own docs say does not work; it points at the authoritative runner.
- GUI start commands removed from README, `START_HERE.md`, `install.md`,
  `reviewer-quickstart.md`, `cross-platform-testing.md`, `reproducibility.md`,
  and `PLATFORM_IDENTITY.json`, and both showcases were regenerated.

## Tooling and CI

- `tools/run_structural_workbench_tests.py`: dropped the excluded controller
  suite, added the Qualification v2 suite.
- `.github/workflows/structural-workbench.yml`: removed `apps/` references and
  added the CLI-reference drift check. The workflow has still **never run** —
  there is no repository.

## Not addressed here

Requires decisions or scientific work, not edits: the absent repository, the
114 unexecuted Qualification v2 cases, community contact channels, the paper's
self-disqualifying impact statement, COI/funding/AI-disclosure approval, the
ActState labelling and SF-CSA reciprocal-best-hit ordering defects, and an
automated independent digest-verification test.

---

# 2026-09-02 — CI gating, the digest chain, and stale current-state claims

A later pass, after the membrane investigation and the collections 2.3/2.4
threshold revisions. Two of the items the section above listed as *not*
addressed are addressed here.

## A non-blocking scope was failing every CI run

Collection 2.4 moved `membrane_orientation` to non-blocking, research-only,
both strata — Mark 1 makes no accuracy claim for it. `summarize_execution.py`
went on returning 1 whenever *any* executed panel failed, so all six OS/Python
jobs of the Qualification v2 workflow went red on every push and on the weekly
schedule for a scope the manifest itself says does not gate the release. The
three release-blocking panels that pass 16/16 were invisible behind it.

- `summarize_execution.py` now reads `non_blocking_scopes` from the manifest and
  exits 1 only when a **release-blocking** panel fails. A non-blocking failure
  is printed and recorded, and does not change the exit code. Blocking status is
  decided per executed stratum and fails closed for a panel that records none,
  so executing `conformational_state:other_proteins` cannot exempt
  `conformational_state:abl_family`.
- `EXECUTION_SUMMARY.json` gained `every_executed_release_blocking_panel_passed`,
  `release_blocking_panels_failed`, `non_blocking_panels_failed`, and a per-panel
  `release_blocking` flag — so "a panel failed" and "nothing that gates the
  release failed" are both readable without inferring either from the exit code.
- `.github/workflows/qualification.yml`: the membrane execution step is
  `continue-on-error`, for the same reason and with the reasoning recorded at
  the step. It still runs, still writes its evidence, and still shows red on its
  own line.
- Falsification, per adoption protocol rule 2, on a copy: with a blocking panel
  corrupted to `failed` the summarizer exits 1; unmodified it exits 0.

## Three of eight recorded digests were stale

`RELEASE_STATUS.json` records a sha256 beside each v2 evidence document and
nothing compared them — the exact defect adoption protocol rule 2 was written
for, and the "automated independent digest-verification test" the section above
deferred.

- `PANEL_MANIFEST.json`, `QUALIFICATION_V2_STATUS.json` and
  `EXECUTION_SUMMARY.json` no longer matched their recorded digests. The
  manifest had been revised twice without the audit or the summary being
  regenerated against it, so the committed summary still described a 114-case
  collection after the 2026-09-01 ABL requirement change took it to **110**.
- Both documents were regenerated from the unchanged execution results, and the
  three digests re-recorded. No execution evidence changed: the four
  `EXECUTION_STATUS.json` digests were already correct and still are.
- New `tools/verify_release_status_digests.py` verifies the whole chain, with
  `--update` for evidence you meant to regenerate. New test
  `test_release_status_digest_chain_matches_the_files` runs it in the reviewer
  suite, so this cannot drift silently again.

## Current-state claims that had gone stale

Each of these understated or misstated the project's own position:

- `README.md`: "requires 114 cases across six panels and **0 are adopted**", with
  adoption and the executor described as outstanding. Four panels are adopted
  and executed, three release-blocking panels pass 16/16 on six OS/Python
  combinations, and the executor runs in CI. Restated with the counts derived
  from `EXECUTION_SUMMARY.json`, and with the second-machine gate — untouched by
  any of it — stated as the reason no scope is qualified.
- `README.md`: the SF-CSA reciprocal-best-hit defect was listed as open. It was
  fixed on 2026-09-01; see `sf-csa/CHANGES.md`. ActState's over-labelling
  screen remains open and is now listed alone.
- `START_HERE.md`: "0 of 114 required cases are adopted and no v2 scientific
  execution has occurred."
- `paper/paper.md`: "Its public cases have not yet been adopted or executed",
  and "all six Mark 1 release-blocking scopes" where collection 2.4 left five.
- `docs/benchmarks.md`: "zero v2 cases have been adopted, and no v2 scientific
  execution has occurred", and the same six/five error.
- `JOSS_CHECKLIST.md`: "pass all six ... of which there are now five" read as a
  contradiction; ABL StateAtlas is 14 records, not 18, since 2026-09-01.
- Test counts: the reviewer selection is **526 passed**, 6 deselected, 1 skipped,
  not 495 — `BASELINE.json` (regenerated from the run, per-suite), `README.md`,
  `CONTRIBUTING.md`, `JOSS_CHECKLIST.md`, `PREPUBLIC_AUDIT.md`, and the pull
  request template. `CHANGES.md` above is a dated record of an earlier pass and
  keeps its own numbers.

## The ActState over-claim

`active_site_disrupted`, the strongest negative label in the closed vocabulary,
was reached whenever a residue at an annotated `ACT_SITE` position fell outside
`CATALYTICALLY_COMPETENT` — a 13-letter set that knows nothing about the role
the position plays or which residue the annotation expects there. Wrong in both
directions: it over-claimed on seven residues without a reference to compare
against, and it was blind to the commoner degradations that stay inside the set
(catalytic Cys to Ser, His to Asn).

The label now requires a position-specific expected residue from an
experimentally validated reference, supplied per accession via
`actstate run --expected-residues`. Without one, a non-competent residue is
still reported `contradicted` and the label caps at `indeterminate`: the
observation is kept, the rationale names the positions that would need an
expectation, and the branch returns immediately so no downstream signal can lift
it into a positive claim. Expectations the pipeline cannot check are rejected,
named, and printed rather than silently ignored. Full record, including the four
existing tests that asserted the old behaviour and how property P3 was restated,
in `activity-state/CHANGES.md`.

This was the second of the two interpretation defects the pre-public audit
recorded, and the last one open. `PREPUBLIC_AUDIT.md`, `JOSS_CHECKLIST.md`,
`README.md`, the workbench README, `docs/code-walkthrough.md`, and the actstate
README are updated to match. ActState's occupancy caveat is untouched and still
open.

## Tooling

- `tools/verify_sfcsa_showcase_case.py` raised `FileNotFoundError` from inside a
  checksum comparison in any published checkout, because the reviewed source
  archive it hashes is deliberately not redistributed. It now fails with a
  message naming the archive, why it is absent, and its recorded digest. It
  still fails: an absent archive is unverified provenance.

## Still not addressed

ActState's occupancy caveat — a non-solvent heteroatom is detected, but its
identity is not proven against the declared cofactor; the exact Anthropic
model/version for the AI usage disclosure, which is a record only the author
holds; public history, independent installation and research-use evidence; and
the second-machine reproduction gate, which no scope has completed.
