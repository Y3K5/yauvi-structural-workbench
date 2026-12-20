# JOSS preparation checklist

This checklist separates retained historical evidence, the changed local
candidate, work that requires the author, and JOSS eligibility gates. The
current draft and records do not authorize a public release or submission.

## Manuscript and retained evidence

- The paper includes Summary, Statement of need, State of the field and
  build-versus-contribute justification, Software design, Validation and
  research use, Research impact statement, Limitations, AI usage disclosure,
  Conflicts of interest and funding, Acknowledgements, and References.
- The current body is 1,750 whitespace-delimited words after excluding YAML front matter, the `# References` section, and image-caption lines; section headings are included. This is within the 750–1,750-word range, at its upper limit, so any further addition needs an equal cut. The 2026-12-09 revision describes all fourteen command-line entry points, the StateAtlas per-residue deviation command, and the RgpB research-use case; the count does not replace review of the final compiled manuscript.
- Qualification v2 collection 2.11 adopts 94 of 110 records across six panels:
  ABL 14, StructQC 16, functional-site context 16, assembly 16, SF-CSA 16, and
  beta-barrel membrane orientation 16. The alpha-helical membrane stratum is
  unadopted and non-blocking.
- The public CI workflows were green on `main` on 2 December 2026 for commit `e2fb4db23752b3d6d37b95e7ec46edbe871a52a5`. The reviewer gate installed from source and ran on macOS and Ubuntu for Python 3.10, 3.11, 3.12, and 3.13, plus Ubuntu arm64, and the Qualification v2 and determinism jobs passed, including a cross-OS and cross-Python byte-for-byte determinism check. The earlier run [35295451246](https://github.com/Y3K5/yauvi-structural-workbench/actions/runs/35295451246) (18 September 2026, commit `7981148e70c5eaa6424e3608f09cd65bcfb35834`) is retained as [sanitized CI observation](../evidence/preparation-2026-09-20/CI_OBSERVATION.json). CI evidence is for those public commits, not for any later uncommitted change.
- The retained aggregate `EXECUTION_SUMMARY.json` reports 67/110 across five
  executed panels and predates the later SF-CSA result. It is a historical
  execution total, not the adopted-record count or a replacement for the later
  CI observation.
- A local offline run on 2026-12-09 reported 1,539 passed, 18 skipped, 5 deselected, and zero failures or errors across 28 suites on macOS arm64 / Python 3.12.0, via `tools/run_structural_workbench_tests.py`. One launcher test skips itself where the machine forbids binding a loopback socket, so a sandboxed run reports 1,538 passed and 19 skipped. The earlier machine-readable record [`OFFLINE_TESTS.json`](../evidence/preparation-2026-09-20/OFFLINE_TESTS.json) captured 684 passed from the 2026-09-20 preparation and predates later test growth.
  A separate case-safety/input-validation suite reports 5 passed in
  [`PUBLIC_CASE_SAFETY_TESTS.json`](../evidence/preparation-2026-09-20/PUBLIC_CASE_SAFETY_TESTS.json);
  keep this count separate from the full offline suite.
- The current wheel was freshly installed into an isolated environment. The
  installed distribution reproduced the public case twice with 12 output files
  byte-identical. The installed-wheel browser check exercised the synthetic
  StructQC flow with zero console errors. See
  [`CANDIDATE_VERIFICATION.json`](../evidence/preparation-2026-09-20/CANDIDATE_VERIFICATION.json)
  and the [research-use handoff](docs/JOSS_RESEARCH_HANDOFF.md). These checks
  establish software behavior and reproducibility, not scientific qualification
  or whether the author considers the case qualifying research use.
- The manuscript describes the public workflow results as historical and makes no claim that they qualify any later uncommitted change. The 2026-12-09 revision is 1,750 words, covers all fourteen command-line tools and the StateAtlas per-residue deviation command, states the current test and CI evidence, adds verified citations (RCSB PDB, AlphaFold DB, UniProt, ChEBI, the PDB Chemical Component Dictionary, Kabsch, PDBx/mmCIF, and the docking and simulation engines) and replaces the wwPDB web citation with Gore et al. 2017. It has not yet been recompiled with Inara since this revision; the earlier build record is [PAPER_BUILD.json](../evidence/preparation-2026-09-20/PAPER_BUILD.json). The author should review scientific claims, citations, disclosures, and metadata, then rebuild and inspect the PDF.

## Local preparation and author handoff

- The documented research-use case is now the Arg-gingipain RgpB from *Porphyromonas gingivalis* (the author's research target), superseding the earlier carbonic anhydrase II example. The CA II worked example under `../examples/structural-portfolio/` is retained as a validation case, not the research-use case. The RgpB case was run on 2026-12-06 on public inputs (RCSB 1CVR and 4IEF and the AlphaFold model of UniProt B2RKU0) through StructQC, structprep, StateAtlas and bio-orient; its worked outputs are recorded locally under `../out-rgpb-case/` (gitignored, not part of the repository). dockprep and pose-evidence did not apply: no docking runtime is installed and the inhibitor is already resolved in the crystal. The author must still decide whether the RgpB case documents qualifying developer research use; it is not independent-human use or biological validation. See the [research-use handoff](docs/JOSS_RESEARCH_HANDOFF.md).
- The current wheel's clean installation and repeated public-case reproduction
  are recorded above. If the artifact selected for any later release differs,
  repeat the installation and case checks against that exact artifact, recording
  its hash, inputs, environment, outputs, and discrepancies. This does not
  retroactively change the historical CI record.
- Have the author review scientific claims, citations, author metadata,
  acknowledgements, funding, conflicts, and the AI disclosure. The current
  manuscript explicitly records that human review is pending.
- Resolve remaining third-party attribution questions and ensure notices match
  the sources actually used. Keep any unresolved licensing decision visible.
- Review the successful draft rendering and build record above, complete the
  author reviews, then rebuild and inspect the exact manuscript and metadata
  selected for any later release.

## JOSS eligibility gates

- Demonstrate more than six months of active public development. The recorded
  public history began on 27 August 2026; the calendar threshold is after
  27 February 2027, conditional on continued substantive public activity.
- Document research use of the software. The developer's own documented use can
  satisfy this requirement; independent adoption is not a prerequisite. The
  public-data case study is complete, but the author's assessment and review of
  whether it meets this criterion remain pending. The exact software revision
  and research-use record must be traceable.
- Confirm journal-facing author, affiliation, ORCID, citation, funding, conflict,
  acknowledgements, and AI-use statements, and complete human review.
- Select and identify the exact release and archive record only after the
  author approves the exact outgoing artifact. Public release, archival deposit,
  and JOSS submission remain separate approval boundaries.

Software tests, benchmark execution, qualification, research use, journal
eligibility, and author approval are distinct claims. Passing one does not
establish another.
