# YAUVI Structural Workbench

Local, evidence-bounded structural protein analysis with deterministic reports
and provenance. Eleven installable Python packages covering eight structural-analysis
workflows, taking protein coordinates to inspectable, checksum-bound evidence.

**This is a pre-public scientific build in open development.** It is not a
released, qualified, or peer-reviewed tool, and it is being prepared as a
candidate for eventual submission to the Journal of Open Source Software. Read
the status section below before relying on any output.

## Modules at a glance

The JOSS paper covers **six workflows plus StructPrep**. Everything else in this repository is
experimental and outside the paper's claims. Software checks do not prove biology.

Each worked example is a run on a public structure, with its PDB entry, outcome and limits. All of
them are listed in [WORKED_EXAMPLES.md](yauvi-structural-workbench/docs/WORKED_EXAMPLES.md); they
document usage, not accuracy.

| Module | What it asks | In the paper? | One worked example |
|---|---|---|---|
| StructQC (`structqc`) | Can I trust these coordinates, and which residues do they cover? | Yes | PDB [2VB1](https://www.rcsb.org/structure/2VB1), hen egg-white lysozyme (quality-01) |
| Membrane orientation (`memorient`) | How does this protein sit in a membrane, and what supports that? Research-only; no accuracy claim | Yes | PDB [2OMF](https://www.rcsb.org/structure/2OMF), the OmpF pore of *E. coli* (membrane-01) |
| State Atlas (`state-atlas`) | Which known conformational state does this structure resemble? Qualified only inside its ABL-family panel | Yes | PDB [4AKE](https://www.rcsb.org/structure/4AKE) and [1AKE](https://www.rcsb.org/structure/1AKE), adenylate kinase open and closed (state-01) |
| SiteContext (`site-context`, with `actstate`) | What evidence supports calling these residues a functional site? | Yes | PDB [1HEW](https://www.rcsb.org/structure/1HEW), hen lysozyme's two catalytic acids (functional-01) |
| AssemblyContext (`assembly-context`) | Which chains touch each other in this assembly? | Yes | PDB [4HHB](https://www.rcsb.org/structure/4HHB), haemoglobin (assembly-01) |
| SF-CSA (`sf-csa`) | Where do structure and sequence comparison agree or disagree? | Yes | PDB [1RX2](https://www.rcsb.org/structure/1RX2) and [1DRF](https://www.rcsb.org/structure/1DRF), bacterial and human DHFR (specificity-01) |
| StructPrep (`structprep`) | Prepare coordinates for the other modules; it answers no scientific question itself | Yes, as infrastructure | none (infrastructure) |
| MD Health (`md-health`) | Is a supplied GROMACS setup consistent, and what do the early run signals show? | No: experimental, outside the paper's claims | none |
| Organism Orient (`bio-orient`) | Which declared sides, neighbours and recorded evidence apply in the protein's organism? | No: experimental, outside the paper's claims | none |
| DockPrep (`dockprep`) | Build a checksum-bound docking job and refuse to guess missing inputs | No: experimental, outside the paper's claims | none |
| PoseEvidence (`pose-evidence`) | What do imported docking poses show, with each engine's scores kept separate? | No: experimental, outside the paper's claims | none |
| Phase 2c membrane path (`domain-orient`, alpha-helical) | Where is the membrane plane for a helical protein? An experimental estimate | No: experimental, outside the paper's claims; independent scientific review is open | none |

**What we claim, as five separate claims.** JOSS eligibility, scientific qualification,
software-test success, scientific execution and external research use are recorded separately, each
with its own source and date, in [`RELEASE_STATUS.json`](yauvi-structural-workbench/RELEASE_STATUS.json)
and [`QUALIFICATION_RECONCILIATION.json`](evidence/preparation-2026-09-20/QUALIFICATION_RECONCILIATION.json).
No one of them stands for another, and the worked examples are none of the five.

## What this is

Eleven installable Python packages covering eight structural-analysis workflows,
plus the documentation, paper, community files, benchmarks, and evidence
showcases that a JOSS reviewer would receive.

Ten packages carry a workflow, the case store, or source acquisition. `structprep` is
**infrastructure**: it prepares coordinates for the others and is not an analysis
scope. It answers no scientific question on its own and is not
release-blocking.

| Package | CLI | Workflow |
|---|---|---|
| `yauvi-structural-workbench` | `yauvi` | Analysis case store |
| `yauvi-structqc` | `structqc` | Coordinate trust |
| `memorient` | `memorient` | Membrane orientation |
| `yauvi-state-atlas` | `state-atlas` | Conformational state |
| `yauvi-site-context` | `site-context` | Functional site |
| `actstate` | `actstate` | Activity state |
| `yauvi-assembly-context` | `assembly-context` | Assembly interface |
| `sf-csa` | `sf-csa` | Structure/sequence function comparison |
| `yauvi-sources` | `yauvi-fetch` | Registered source acquisition |
| `yauvi-bio-orient` | `bio-orient` | Declared sides, neighbors and recorded evidence (experimental) |
| `structprep` | `structprep` | Structure preparation (infrastructure) |

Bio-Orient is an additive local development workflow. Its chemistry checks, expanded
membrane contexts, and static graphs do not add a qualified scope to the frozen
Mark 1 collection. See [its input contract and examples](software/bio-orient/README.md).

Region explorer is an additional experimental workflow within the existing Workbench package. It maps exact source annotations, displays represented component contacts and supports separate review receipts and offline region replay. Try the bundled synthetic region example or read [the input, viewer and replay guide](yauvi-structural-workbench/docs/REGION_EXPLORER.md). The CCD reader now decodes quoted CIF identities without changing coordinates, reference chemistry or review flags.

## Current local verification

The most recent *recorded* reviewer-suite run, with its date, machine and counts, is [`OFFLINE_TESTS.json`](evidence/preparation-2026-09-20/OFFLINE_TESTS.json); it describes the September 2026 preparation build, not later changes. Run `python tools/run_structural_workbench_tests.py` for the count on your own machine. A passing test run does not establish scientific qualification or independent reproduction.

Archived receipts from earlier builds remain in the tree. They describe those builds, and they are not the current suite count:

- [Region/review/replay receipt](yauvi-structural-workbench/docs/REGION_EXPLORER_TESTS.json)
- [Bio-Orient checks and limitations](software/bio-orient/VERIFICATION.md)
- [`OFFLINE_TESTS.json`](evidence/preparation-2026-09-20/OFFLINE_TESTS.json)
- [`PUBLIC_CASE_SAFETY_TESTS.json`](evidence/preparation-2026-09-20/PUBLIC_CASE_SAFETY_TESTS.json), a separate safety run that is not added to the suite count
- [`CANDIDATE_VERIFICATION.json`](evidence/preparation-2026-09-20/CANDIDATE_VERIFICATION.json)

Start with [`yauvi-structural-workbench/START_HERE.md`](yauvi-structural-workbench/START_HERE.md),
then [`docs/quickstart.md`](yauvi-structural-workbench/docs/quickstart.md) and
[`docs/cli-reference.md`](yauvi-structural-workbench/docs/cli-reference.md).

## Running the tests

```bash
python -m pip install -e ".[dev]"
python tools/run_structural_workbench_tests.py
```

That install follows open lower bounds. To repeat a recorded resolution, pass
the constraint file for this machine as described in
[Installation](yauvi-structural-workbench/docs/install.md#pinned-dependencies).

**Use an interpreter whose architecture matches the machine.** On Apple Silicon
that means an arm64 Python 3.10–3.13:

```bash
python -c "import platform; print(platform.machine())"   # expect arm64, not x86_64
```

A mismatched interpreter — most easily an x86_64 conda running under Rosetta —
can acquire wheels whose compiled extensions will not load:

```
ImportError: dlopen(.../Bio/PDB/ccealign.cpython-312-darwin.so):
  (mach-o file, but is an incompatible architecture (have 'arm64', need 'x86_64'))
```

The runner's preflight catches declared-version drift and refuses rather than
reporting failures that describe the environment. An architecture mismatch is
not a version mismatch, so it slips past that guard and lands later as roughly
two dozen pytest collection errors that look like broken code and are not.

`ModuleNotFoundError: No module named 'yauvi_platform'` (or `yauvi_sources`) has
the same character: it means the editable install did not take, not that a module
is missing. Both failure modes are environment reports, not test results.

## Boundary

The current local development build packages both the command-line tools and a
standalone loopback browser. Start it with `yauvi --workspace ./my-analysis workbench open`, which starts the application and opens a browser on it; `workbench serve` starts the same application without opening one.
Both interfaces use the same structural analysis store and scientific engines.
The published commit recorded in the implementation baseline predates this extraction;
publication of these changes remains pending review.

Also excluded: private projects and campaign data, the 12 MB of downloaded
third-party benchmark coordinates (the source lock ships, the files do not), and
the out-of-scope module directories.

## Status — not submission-eligible

Assembling a working build does not clear the publication gates. What still
blocks submission:

- **The public-history gate remains open.** Public development began on
  2026-08-27; more than six months of active development would be reached only
  after 2027-02-27, conditional on continued substantive public activity.
- **The changed local candidate is not scientifically qualified.** Collection
  2.11 adopts 94/110 records. The retained single-machine summary reports
  67/110 across five executed panels and predates recorded SF-CSA execution.
  Separately, public CI run [35295451246](https://github.com/Y3K5/yauvi-structural-workbench/actions/runs/35295451246)
  passed its configured blocking gate on commit
  `7981148e70c5eaa6424e3608f09cd65bcfb35834`; this is historical CI job
  evidence, not qualification of the changed candidate. Membrane coverage is
  beta-barrel-only and research-only/nonblocking. These records do not form a
  combined accuracy score; see
  [`QUALIFICATION_RECONCILIATION.json`](evidence/preparation-2026-09-20/QUALIFICATION_RECONCILIATION.json).
- A fresh installed-wheel case reproduction and synthetic StructQC browser flow
  are recorded, but independent-human research-use interpretation remains
  pending. Software checks and reproducible output do not establish biological
  validity. Author review of scientific claims and journal-facing disclosures
  remains open.
- Both interpretation defects the pre-public audit recorded are now closed.
  SF-CSA computed reciprocal-best-hit after structural classification, so
  `probable_same_function` was unreachable end-to-end; fixed 2026-09-01
  ([`sf-csa/CHANGES.md`](software/sf-csa/CHANGES.md)). ActState reached
  `active_site_disrupted` from membership in a broad residue set, which is not a
  position-specific chemistry test; narrowed 2026-09-02 to require an expected
  residue from a validated reference
  ([`activity-state/CHANGES.md`](software/activity-state/CHANGES.md)). ActState's
  occupancy caveat is unchanged and still open: a non-solvent heteroatom is
  detected, but its identity is not proven against the declared cofactor.

Community channels are in place — see [`CONTRIBUTING.md`](CONTRIBUTING.md),
[`CODE_OF_CONDUCT.md`](CODE_OF_CONDUCT.md),
[`SECURITY.md`](SECURITY.md), and
[`SUPPORT.md`](SUPPORT.md). This is a
single-maintainer project with no conduct committee and no response-time
commitment, which those documents state directly rather than imply.

Passing local tests is not JOSS acceptance and not external scientific
validation. See [`CHANGES.md`](CHANGES.md) for how this distribution was assembled and what
was corrected in the process.

## Protein function records and unknown investigations

[Use the local function-record capability](yauvi-structural-workbench/docs/protein-function-records.md) to inspect a supplied hash-pinned catalogue, explicit location/partner/function gaps and proposed investigations with native revision/checksum exports. No proteome or saved study is bundled, and no predictor executes. An explicitly invented offline example is provided for software review.
