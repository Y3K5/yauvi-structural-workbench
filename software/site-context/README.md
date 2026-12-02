# SiteContext

SiteContext maps declared functional residues and cofactors onto checksum-bound
coordinates. Catalytic roles, observed ligands, residue geometry, and predicted
pockets remain separate evidence legs.

```bash
site-context run --manifest STRUCTURE_EVIDENCE.json --structure model.pdb \
  --annotations sites.json --pocket-result fpocket.json --out out
```

Annotations use reference-sequence positions. A site with no unique StructQC
mapping remains unresolved. Cofactor identities match exact component or
declared ChEBI mappings; unknown synonyms are never silently accepted.

A cofactor state of `observed_match` means the declared component is present
somewhere in the file. When every matched copy lies more than 6 Å (heavy atoms)
from every annotated site residue that has coordinates, the call keeps its state
and adds `site_proximity: "elsewhere_in_file"` with the nearest distance, site
position and copy. When no annotated site residue has coordinates it adds
`site_proximity: "not_evaluable"`. A match within 6 Å of a site residue carries
no extra field, so earlier results read the same. Proximity is not occupancy.

A modified residue that StructQC maps under its parent letter (MSE, SEP, TPO,
PTR or HYP, written as HETATM) is read as the site residue. Its role is compared
using the parent letter, and the site adds `modified_component_id` and a note
that whether the modification preserves the role is not assessed. It is still
listed among the file's hetero groups. A modified residue that StructQC leaves
unmapped (for example CSD) remains an unresolved mapping.
