## 2026-12-21 — added residues get no reference position

- mmCIF files name residues that are not part of the natural sequence: expression tags, linkers,
  cloning leftovers, added start residues, and parts linked to another protein. With a reference
  sequence these were placed by letters alone, so a tag could get a `sequence_index` far away.
  They now have none, with `no_position_reason` and a warning, unless the reference contains them.
- `left_out_residues` in the chain summary counts them. The SEQADV and DBREF lines of a PDB file
  are read the same way. An added residue with the right letter beside the protein is marked with
  `sequence_index_alternatives`, "or none".
- Links with a long accession (DBREF1 and DBREF2) are read. When a link is missing or unreadable, the letters decide, as
  without notes. Of two fused parts that resemble the reference, the one that fits clearly better counts.
- Correction: the README said that a tag residue paired with a position has a differing letter.
  Often the letter is the same.
- A file without such notes gives the same result as before.
- Qualification v2 moves to
  collection 2.13, which restates two cases, 2MZQ and 8SSN, without their tag residues. No gate,
  threshold, split or source changes.
  Software checks do not prove biology.

## 2026-12-20 — residues beside a gap get the right reference position

- With a reference sequence, a residue at the edge of a missing stretch could get a
  `sequence_index` on the wrong side of it, without a warning, when the same letter stood on
  both sides. Positions now follow the mmCIF position labels, else the bonds between residues.
- `sequence_index_alternatives` on a residue and `undecided_residues` in the chain summary are
  new. They appear only where a residue fits another place about equally well, with a warning.
- `profile` uses the same placement for the first mapped position.
- Several protein chains with neither `--chain` nor `--per-chain` are placed as before.
- No qualification record, threshold or collection version changes. Software checks do not
  prove biology.

## 2026-12-20 — a validation report of another protein is refused

- `run` and `analyze` compare the validation report with the structure. Before, the report of
  any entry was imported without a word. A report that names another PDB entry, or declares
  another file checksum, is now refused (exit code 2).
- `external_validation.identity` is new. It says whether the report matches by exact checksum,
  by entry and revision, by entry only, or not at all. A report that names an entry the file
  does not confirm also brings a warning.
- A report that names nothing is imported as before, and is labeled `unverified`. Metrics,
  other output fields and exit codes are unchanged, and no output changes without a report.
- No qualification record, threshold or collection version changes. Software checks do not
  prove biology.

## 2026-12-19 — a modified residue is not a chain break

- `chain_breaks` is counted along the bonded chain. A modified residue that the sequence
  map leaves out, and a chromophore fused from several residues, no longer count as a
  break. A free modified residue that is not bonded into the chain changes nothing.
- A gap beside a residue without its C or N atom is now found, from a CA to CA distance
  over 4.2 A. Before, it was missed.
- No other output field changes. The residue map is the same.
- Qualification v2 moves to collection 2.12. No gate reads `chain_breaks`; every case
  that passed still passes. Five new tests, three of which fail on the old code; one
  existing test recorded the old count on purpose and was updated. Software checks do
  not prove biology.

## 2026-11-28 — `structqc profile`: say what kind of structure file this is

- New read-only subcommand `structqc profile` (and `structqc.profile.profile_structure`)
  writes `STRUCTURE_PROFILE.json`, schema 1.0
  (`schemas/structure_profile.schema.json`, fields explained in
  `schemas/structure_profile.md`). Each fact has a value, a source (`detected`, `declared`
  or `unknown`) and its evidence; an unknown fact's value is null.
- It reads the file with the same parser and residue selection as `structqc run`, and also
  finds modified polymer residues that `structqc run` leaves out, saying how `run` handles
  each one. Membrane class, protein family, numbering scheme and signal-peptide length are
  recorded only when declared. Predicted-model markers come from the header, never the
  file name.
- `structqc run`, `validate`, `describe` and `fetch` are unchanged: their outputs are
  byte-identical to before on synthetic stand-ins for every adopted invocation shape. Only
  the top-level `structqc --help` lists the new subcommand. Software-tested on synthetic
  structures only; software checks do not prove biology.

## 2026-11-27 — per-chain mapping, DNA/RNA residues and PAE size

- New opt-in `--per-chain` (and `analyze(per_chain=True)`): the reference is aligned to each
  protein chain separately, so each chain gets its own residue map and coverage figure
  (`chain_summaries[].completeness`; top-level `completeness.state` is
  `evaluated_per_chain`; `RUN_MANIFEST.json` records `per_chain: true`). Refused together
  with `--chain`. Without the option, output is byte-identical to before for protein-only
  inputs (and a matching PAE), and the multi-chain warning stays, now covered by tests.
- New `protein_chain_ids()`: the chain IDs in one model that hold amino-acid residues, read
  as `analyze` reads them. The Workbench uses it to refuse the ambiguous multi-chain case.
- DNA/RNA residues are left out of the protein sequence and counted per chain, with a
  warning, instead of becoming `X` and counting as non-standard.
- A PAE matrix whose size differs from the selected model's amino-acid residue count is
  refused.
- No adopted qualification record changes: none of their selected chains contains a
  nucleic acid, all four AlphaFold PAE sizes match their models, and the qualification
  runner calls the default command, which is unchanged. Software checks do not prove
  biology.

## 2026-09-11 — a reference spread across six chains is not full coverage

Diagnostic change in `analyze`, recorded here because it changes what a manifest means
to a reader, not what any number is.

A single-copy reference aligned against several concatenated chains spreads across
them: reference position 1 lands in one chain, position 2 in the next.
`coverage_fraction` counts distinct mapped reference positions, so the concatenation
still scored **1.0** with no warning. On PDB 8DBK, a six-chain cryo-EM hexamer, a run
with no `--chain` reports `coverage_fraction: 1.0`, `mapped_residues: 318` and
`coordinate_residues: 1868` — a manifest that looks authoritative and whose per-chain
residue map is unusable. The same run with `--chain B` reports 0.993711 over 316
residues at `identity_fraction` 1.0.

That silence produced a wrong result downstream. A 30-entry survey of catalytic-loop
occupancy came back with an implausibly tidy "exactly one chain per entry resolves the
loop" pattern, which was this line distributing one reference across six chains. It was
caught only because the regularity was too neat to believe.

`analyze` now appends a warning whenever `chain` is None and more than one polymer
chain is present, naming the chains and saying what `coverage_fraction` actually
counted.

**Why a warning and not a refusal.** Refusing is the stronger fix and remains the right
end state. One adopted qualification record — the declared clean multichain control —
runs with no chain selected and carries a frozen `coverage_fraction`, and the panel's
immutability policy forbids editing a threshold in place: changing that number requires
a new collection version with a recorded revision. Making the ambiguity visible changes
no number and can ship now; the refusal should follow with the collection bump.

No output field changed, no threshold moved, and `warnings` was already part of the
contract. Tests unchanged: 8 passing.
