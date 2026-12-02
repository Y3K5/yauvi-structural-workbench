# YAUVI PoseEvidence

`pose-evidence` imports local Vina, HADDOCK3, or read-only ClusPro poses and
reports method-appropriate clusters, contacts, clashes, geometry proxies,
restraint satisfaction, native-site overlap, state sensitivity, and repeated
seed consistency. Engine scores and units remain separate.

## What a pose configuration must declare

PoseEvidence refuses (exit 2, with the reason) instead of guessing.

- **`ligand_chains`** on every pose: a non-empty list of the chain IDs in that
  pose file that are the ligand. A blank chain ID is written `"_"`. A named
  chain that is not in the file is refused.
- **`model`** (a whole number) on a receptor or pose whose file holds more than
  one `MODEL`, for example a multi-pose PDBQT. Models are never merged; list one
  pose entry per model you want assessed.
- **`"waters": "exclude"` or `"include"`** at the top level when the receptor or
  a selected ligand contains water.
- **An element** for every atom: the element column (columns 77-78), or, in a
  file ending `.pdbqt`, the AutoDock atom type. When it is blank, it is read
  from the residue name only for standard residues, water, and single-atom ions;
  any other atom is refused.

Residues are identified by chain, number, and insertion code. In
`native_site_residues` and `required_contact_pairs`, `["A", 52]` means residue
52 without an insertion code and `["A", 52, "A"]` means residue 52A.

Non-water `HETATM` groups in the receptor file are counted as receptor atoms and
listed under `receptor_hetero_groups`; remove them from the file if they were
not part of the docked receptor.

These checks stop known wrong answers. They do not qualify PoseEvidence for any
protein type.
