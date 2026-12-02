# StructQC

StructQC binds a protein structure to an explicit identity, provenance class,
coordinate checksum, model, chains, and residue map before another module is
allowed to interpret it. It accepts PDB and mmCIF, an optional reference FASTA,
declared provenance JSON, and AlphaFold-style PAE JSON.

It never certifies experimental provenance from a filename or header. Missing
provenance is `unknown`; a recognizable predictor header is recorded only as a
warning. Experimental B-factors and predicted-model pLDDT are kept distinct.

```bash
structqc validate --structure model.pdb --provenance provenance.json
structqc run --structure model.pdb --provenance provenance.json --out out
structqc profile --structure model.pdb --out out
structqc describe
structqc fetch --plan
```

Outputs are deterministic and contain no absolute paths:

- `STRUCTURE_EVIDENCE.json`
- `RESIDUE_QUALITY.tsv`
- `STRUCTURE_LAYER.json`
- `RUN_MANIFEST.json`

The module reports coordinate evidence. It does not establish native structure,
function, biological assembly, or experimental validity.

## Files with several chains

With no `--chain`, StructQC aligns the one reference sequence against every chain laid
end to end. Coverage then counts reference positions found anywhere in that
concatenation, so a two-chain homodimer still reads `coverage_fraction: 1.0` while half
of its residues have no reference position. The run writes a warning when this happens
(since 2026-09-11). **This default is unchanged and still misleading on the command
line**: adopted qualification records depend on it, so changing it needs a new
collection version. Choose one of:

- `--chain A` — one chain, one residue map;
- `--per-chain` — one residue map and one coverage figure per protein chain, in one run.
  Each chain summary carries its own `completeness`; there is no single whole-file
  coverage number. It cannot be combined with `--chain`.

The Structural Workbench refuses the ambiguous case: a StructQC task with a reference
sequence, more than one protein chain, and neither a chain nor per-chain mapping does
not start. Per-chain mode is software-tested only, on synthetic structures. Software
checks do not prove biology.

## Other input checks — 2026-11-27

- DNA and RNA residues are no longer read as unknown amino acids (`X`). They are left out
  of the protein sequence, counted per chain (`nucleic_acid_residues`) and named in a
  warning.
- A PAE matrix must be as large as the selected model's amino-acid residue count; any
  other size is refused.
- Known limit, unchanged: modified residues other than MSE, SEP, TPO, PTR and HYP are
  still left out without a warning, and the gap they leave can count as a chain break.
  One adopted record depends on this, so the fix waits for the next collection version.
- Known limit, unchanged: the word CHAIN in a file header (for example a PDB `COMPND … CHAIN:`
  record) is read as the predictor name Chai, so `structqc run` warns "header mentions CHAI"
  when it should not; no number changes, saved records carry the warning, and the fix waits
  for the next collection version.

## Structure profile — 2026-11-28

`structqc profile` writes `STRUCTURE_PROFILE.json`: what kind of structure file this is,
before any module decides whether it is qualified for it. Each fact has a value, a source
(`detected` from the file, `declared` by you, or `unknown`) and its evidence. It reads the
file with the same parser and residue selection as `structqc run` and changes no other
output; `structqc run` and its known limits are unchanged.

```bash
structqc profile --structure model.cif --out out
structqc profile --structure model.pdb --reference-fasta reference.fasta \
  --membrane-class none --protein-family ABL1 --out out
```

- Detected: polymer chains by type (protein, DNA, RNA), groups of identical chains, model
  count, experimental method from the header, predicted-model markers in the header (never
  the file name), insertion codes, every modified polymer residue and how `structqc run`
  reads it, water, ions and other ligands, numbering gaps and chain breaks, atom count and
  the longest chain ID. With a reference: how many reference residues precede the first
  mapped residue, reported as exactly that and not as a signal peptide.
- Declared only, never guessed: provenance, membrane class, protein family, reference
  numbering scheme and signal-peptide length.

Every field is explained in [schemas/structure_profile.md](schemas/structure_profile.md); the
contract is [schemas/structure_profile.schema.json](schemas/structure_profile.schema.json).
Software-tested on synthetic structures only; detection on archive entries is not yet
benchmarked. Software checks do not prove biology.

## CCD lexical identity checks

Local CCD parsing decodes CIF quotation syntax using Gemmi, preserving atom primes, component identity and null markers. General synthetic tests cover quoted/bare identities across amino acids, ligands, sugars and lipids, matching/inverted centers, missing atoms, alternative conformers, ambiguity, reference checksums and proper transformations. This reader correction changes no coordinates or chemical assignments; existing findings require their own separate review.
