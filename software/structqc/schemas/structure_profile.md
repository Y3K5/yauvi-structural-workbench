# Structure profile (`STRUCTURE_PROFILE.json`), version 1.0

`structqc profile` says what kind of structure file it has been given, before any module
decides whether it is qualified to analyse it. It reads the file, records what it can see,
records what you tell it, and leaves everything else as unknown. It changes no other
StructQC output: `structqc run` reads and writes exactly what it did before.

```bash
structqc profile --structure model.cif --out out
structqc profile --structure model.pdb --reference-fasta reference.fasta \
  --provenance provenance.json --membrane-class none --protein-family ABL1 \
  --numbering-scheme "UniProt precursor" --signal-peptide-length 0 --out out
```

- **In:** one PDB or mmCIF file; optionally `--model` (default 0), a reference FASTA, a
  provenance JSON (the same format `structqc run` takes), and four declarations.
- **What happens:** the file is read with the same parser and the same residue selection
  as `structqc run`. Each fact is written with a value, a source and its evidence.
- **Out:** `out/STRUCTURE_PROFILE.json`. Keys are sorted and nothing depends on the time or
  the folder, so the same inputs on the same installation give byte-identical files (the
  Biopython version that parsed the file is recorded). The file holds the input file name
  and checksums, never a folder path. Exit code `0` when written, `2` for invalid
  input. Unknown facts are normal and do not change the exit code.

The machine-readable contract is [`structure_profile.schema.json`](structure_profile.schema.json)
(JSON Schema 2020-12).

## The three sources

| Source | Meaning | Value |
|---|---|---|
| `detected` | read from the coordinates or the file header | the reading |
| `declared` | you supplied it; the file was not consulted | what you supplied |
| `unknown` | neither detected nor declared | always `null` |

Four facts can only ever be `declared` or `unknown`: membrane class, protein family, reference
numbering scheme and signal-peptide length. Reading them off coordinates is a research problem,
so version 1 never guesses them.

## Top-level fields

| Field | What it holds |
|---|---|
| `schema_id`, `schema_version` | `structure_profile`, `1.0` |
| `module_id` | `structure_quality` (StructQC) |
| `producer` | package, version, command (`profile`) and the Biopython version that parsed the file |
| `coordinate` | file name, SHA-256, format (`pdb` or `mmcif`) and the model the chain facts describe |
| `input_sha256` | checksums of the structure and, when given, the reference sequence and provenance JSON |
| `reference` | the reference ID from the FASTA header, and whether a sequence was supplied |
| `facts` | the eighteen facts below |
| `warnings` | disagreements worth reading, such as a predictor named in the header of a file declared experimental |
| `limitations` | what a profile cannot tell you |

## Facts read from the file (`detected`)

Chain, residue and atom facts describe one model, `coordinate.selected_model`.

| Fact | Value | How it is read |
|---|---|---|
| `polymer_chains` | one row per chain that has polymer residues: `polymer_type` (`protein`, `dna`, `rna`, `mixed`, or `other` when only unclassified residues are present) and counts of all, amino-acid, DNA, RNA and other polymer residues | Residues the file marks `ATOM` are polymer (water excepted). A `HETATM` residue is polymer when it is bonded into the chain by a peptide (C–N) or phosphodiester (O3′–P) bond within 2.0 Å, the cut-off `structqc run` uses. Standard DNA and RNA residue names are the ones `structqc run` already keeps out of the protein sequence. |
| `identical_sequence_groups` | groups of chains whose resolved residues have identical component IDs in the same order | Strict on purpose: two copies of one protein with different unresolved ends fall into different groups. |
| `model_count` | number of models | As the parser reads them (`MODEL` records, or mmCIF model numbers). |
| `experimental_method` | the method(s) as written, for example `X-RAY DIFFRACTION` | PDB `EXPDTA` record or mmCIF `_exptl.method`. `unknown` when the file has neither. |
| `prediction_markers` | a list, possibly empty | Predictor names (AlphaFold, ColabFold, OpenFold, Chai, Boltz, ESMFold, RoseTTAFold) matched as whole names in the header, and mmCIF ModelCIF (`_ma_…`) categories. **The file name is never used.** A marker is a hint, not provenance. |
| `insertion_codes` | locations such as `H:52A` | Polymer residue numbers that carry an insertion code. |
| `modified_residues` | one row per component ID: kind (`amino_acid`, `nucleotide`, `unknown`), copies, locations, and `structqc_run_handling` | Every polymer residue whose component ID is not a standard amino acid or nucleotide, not only the five StructQC maps. `structqc_run_handling` says what `structqc run` does with it today: `mapped_to_parent` (MSE, SEP, TPO, PTR, HYP), `kept_as_unknown` (read as `X`), or `left_out` (dropped from the residue map). |
| `hetero_groups` | `water`, `ions` and `other_ligands`, each a list of component ID, copies and chain IDs | Residues not bonded into a polymer. Water: HOH, DOD, WAT, H2O, D2O, TIP3, SOL. Ions: monatomic ion component IDs on a fixed list in `profile.py` (for example NA, K, MG, CA, ZN, FE, CL). Everything else, including polyatomic ions such as sulfate and phosphate, is an other ligand. |
| `unresolved_stretches` | per polymer chain, the numbering gaps: the residue before, the residue after, how many numbers are skipped | A jump in residue number between consecutive polymer residues. Insertion codes are not gaps (52, 52A, 53 is continuous). |
| `chain_breaks` | per chain with amino-acid residues, how many breaks and after which residue | Peptide C–N distance over 2.5 Å, the distance `structqc run` uses. Modified residues that `structqc run` leaves out are included here, so this count can be lower than `structqc run`'s; DNA and RNA are not evaluated. |
| `atom_count` | number of atoms | Atoms in the selected model; an atom with alternate locations counts once. |
| `longest_chain_id` | the longest chain identifier's length in characters, and the first such ID | PDB format holds one character; large mmCIF entries use two or more. |

## Facts that need a reference sequence

| Fact | Value | How it is read |
|---|---|---|
| `reference_leading_residues` | per protein chain: reference length, reference residues before the first mapped position, that first position, mapped residues and identity fraction | The same global alignment `structqc run --per-chain` uses, one chain at a time. It is reported as exactly that count. It is **not** called a signal peptide: a longer reference can also mean a propeptide, a tag, or residues that are simply unresolved. `unknown` without a reference. |

## Facts only you can supply (`declared`)

| Fact | Option | Allowed values |
|---|---|---|
| `declared_provenance` | `--provenance` | the provenance JSON `structqc run` accepts: class `experimental`, `predicted` or `unknown`; an experimental class requires a method |
| `membrane_class` | `--membrane-class` | `none`, `alpha-helical`, `beta-barrel`, `unknown` (declaring `unknown` is itself a declaration) |
| `protein_family` | `--protein-family` | one line, 1 to 200 characters, for example `ABL1` |
| `reference_numbering_scheme` | `--numbering-scheme` | one line, 1 to 200 characters, for example `UniProt precursor` or `mature` |
| `signal_peptide_length` | `--signal-peptide-length` | a whole number, 0 or more |

## Warnings

- A predictor named in the header, or ModelCIF categories, when provenance is undeclared or
  `unknown`: the marker is recorded but not promoted to provenance.
- The same marker when provenance is declared `experimental`: the two disagree.
- Modified residues that `structqc run` leaves out, or reads as `X`.

## Known limits (version 1.0)

- Software-tested on synthetic structures built at test time only. No claim is made that
  detection is correct on archive entries until a benchmark stratum says so.
- Unresolved stretches come from residue numbering. Residues missing at a chain's ends, and the
  header's own missing-residue records (PDB `REMARK 465`, mmCIF
  `_pdbx_unobs_or_zero_occ_residues`), are not read.
- `MODRES` and `_pdbx_struct_mod_residue` header records are not read; modified residues are
  found from the coordinates.
- A modified residue that is bonded only through side-chain atoms, or lacks its backbone atoms,
  is not recognised as polymer and appears as a ligand.
- Chain facts describe one model; models of an ensemble are assumed to share their chains.
- The schema file sits in the source tree beside this page; it is not installed with the
  package.
- Membrane class and protein family are never inferred.

Software checks do not prove biology.
