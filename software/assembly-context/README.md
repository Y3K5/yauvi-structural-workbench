# AssemblyContext

AssemblyContext measures contacts and surface burial in a supplied biological
assembly. It consumes a checksum-bound StructQC manifest and refuses to infer an
assembly from a structure title. PDB and mmCIF inputs are supported; an mmCIF
asymmetric unit that declares unapplied assembly operators is blocked until an
expanded biological assembly is supplied.

```bash
assembly-context run \
  --manifest STRUCTURE_EVIDENCE.json \
  --isolated query.pdb --assembly assembly1.cif \
  --subject-chain A --relationship exact_protein --out out
```

Contact geometry, buried solvent-accessible surface area, and occlusion are
evidence from one coordinate state. They are not native exposure, binding, or
functional claims.

## What is read, and three opt-in choices

By default AssemblyContext reads the first model of the assembly file and counts
every atom except hydrogen as a possible contact, so waters, ligands, metals and
ions count. Surface area uses what the SASA backend reads: the FreeSASA command
line skips HETATM records and hydrogens, while the Biopython fallback uses every
atom in the file. FreeSASA always receives a PDB file: when a chain name is
longer than one character (symmetry copies such as `A-2`), each chain gets a
temporary one-letter name for that step and the real names are restored in the
result; more than 62 chains is refused under FreeSASA. `complete` says only
whether every expected chain is present; it does not count unresolved residues.

These defaults are unchanged, so earlier results reproduce. When the assembly
file holds more than one model, the result records `model_selection` and a
warning, which `run` and `validate` also print. Three options change what is
read, and each choice made is written into `config` and the result. They are not
yet listed in `--help`.

| Option | Effect |
|---|---|
| `--model N` | Read model `N`, numbered as in the file. |
| `--atom-scope as_read`, `no_waters` or `polymer_only` | Name what counts as contact and surface. `no_waters` leaves out water; `polymer_only` keeps only amino-acid and nucleotide residues, taken from the file's own polymer labels in mmCIF, and by name in PDB files. A named scope other than `as_read` uses the same atoms for contacts and for both surface values, and asks FreeSASA to read the HETATM records it kept. The result gains `atom_selection`. |
| `--report-unresolved` | Add `unresolved_residues`: chain breaks, unobserved residues the file declares, and which of them sit next to the interface. `complete` is unchanged. |

Python callers pass `model`, `atom_scope` and `report_unresolved` to `analyze`.
