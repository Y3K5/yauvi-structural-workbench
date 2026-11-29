# YAUVI DockPrep

`dockprep` builds checksum-bound local docking jobs for small molecules,
protein-protein pairs, and protein-peptide pairs. It validates exact residue
mapping, chemistry, source terms, conformational state, and human approval
before execution. Runtime absence creates a named blocked evidence leg.

Vina scores and HADDOCK scores retain their engine meaning and are never called
affinity or biological activity.

## Waters, metals, and cofactors

`preparation.retained_waters`, `preparation.metals`, and
`preparation.cofactors` are your declarations. When one is left out, the job
records it as `"not_declared"` and names it in `preparation_not_declared`. An
empty list means you declared that there are none. DockPrep does not inspect the
receptor structure for them.
