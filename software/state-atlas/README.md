# StateAtlas

StateAtlas compares static structures, multi-model ensembles, or MD trajectories
to a two-sided reference set of experimentally supported conformations. Its
labels are deliberately bounded to structural resemblance:
`active_like`, `inactive_like`, `mixed`, or `unresolved`.

```bash
state-atlas run --manifest STRUCTURE_EVIDENCE.json --structure ensemble.pdb \
  --reference-set references.json --out out

# MD trajectory support requires: pip install 'yauvi-state-atlas[md]'
state-atlas run --manifest STRUCTURE_EVIDENCE.json --topology top.pdb \
  --trajectory run.xtc --pbc none --stride 10 \
  --reference-set references.json --out out
```

Reference sets must contain experimental active and inactive structures, state
evidence, a maximum interpretable RMSD, and a between-state margin. StateAtlas
reports unresolved frames in every denominator; it never hides them.
When the best active and inactive RMSDs are exactly equal, the frame is
unresolved even if the minimum margin is zero, and `best_reference` is null
(blank in TSV) because neither state has a closer reference.


## Per-residue cross-structure deviation

A whole-chain RMSD can average away a catalytic residue that has moved several
angstroms. The `per-residue` command reports Cα deviation position-by-position
after superposing the query onto another structure, with three guards that keep
the reading honest:

- **Alignment-based correspondence.** Residues are matched by global sequence
  alignment to a reference sequence, so offset numbering, gaps, insertions, and
  modified residues (for example CSD for an oxidised cysteine) are handled rather
  than assumed away.
- **Substitution flagging.** Any aligned position whose residue identity differs
  is flagged and excluded from mechanistic interpretation by default; a swapped
  side chain is not a conformational change.
- **Noise floor.** When several copies of the same chain are supplied, their
  pairwise per-residue deviation gives an interpretability threshold (p99).
  Deviations at or below it are reported as not interpretable.

```bash
state-atlas per-residue --manifest STRUCTURE_EVIDENCE.json \
  --reference-sequence uniprot.json \
  --structure mature.cif --chain A \
  --against proform.cif --against-chain B \
  --domain-range 230-580 \
  --noise-copy B --noise-copy D \
  --out out
```

An optional `--domain-range` restricts the Kabsch superposition to reference
positions (for example the catalytic domain) so a rigid-body domain swing cannot
masquerade as local motion. It takes one range (`230-580`) or several,
comma-separated (`16-140,153-215`), so flexible loops can be left out of the fit
while the rest of the chain is fitted together. Ranges are sorted; overlapping,
empty, or reversed ranges are rejected as input errors. Outputs are
`PER_RESIDUE_DEVIATION.json`, a `PER_RESIDUE_DEVIATION.tsv` table with
per-residue B-factors, and a ranked `TOP_DEVIATIONS.tsv`.

### Which positions the noise floor uses

The pooled noise-floor statistics (RMSD, median, p95, p99, max) and the
`per_position_max_A` field are computed over the same superposition ranges as the
fit, exactly as for a single range. Residues outside the ranges are therefore not
in the pooled floor. The per-position floor values used by `--floor-mode
per-position` (below) cover every position a pair of copies shares, including
residues excluded from the fit, so an excluded loop is still compared with its
own copies. The run records this in `floor_policy.statistics_positions` and
`floor_policy.per_position_values_cover` (JSON and `RUN_MANIFEST.json`).

A caution when the ranges exclude flexible loops: the pooled p99 then describes
the fitted core only and is usually much smaller than it would be over the whole
chain, so it may no longer be a fair threshold for the excluded loops.

### Floor modes

`--floor-mode global` (default) applies one threshold, the pooled p99, to every
residue. One or two floppy loops in the copies can inflate that p99 enough to hide
real motion of ordered residues elsewhere.

`--floor-mode per-position` (opt-in; needs at least two `--noise-copy` entries)
uses, for each residue,

    threshold(p) = max(copy-to-copy deviation at p, floor RMSD)

The copy-to-copy deviation at one position is a single noisy draw of that
position's true variability; with one pair of copies it can be near zero by
chance, and used alone it would flag almost everything. The pooled floor RMSD
(the typical copy-to-copy discrepancy) is therefore the lower bound. RMSD rather
than the median because the distribution is heavy-tailed; rather than p99 because
a few floppy loops should not set the bar for the ordered core, which is the
problem this mode exists to fix. A position that no pair of copies shares has no
evidence of its own and keeps the global p99, recorded as
`global_p99_fallback`. In this mode there is no single threshold, so
`interpretation_threshold_A` is `null`.

Every residue row records `noise_floor_position_A` (its raw copy-to-copy value),
`noise_floor_threshold_A` (the threshold actually applied), and
`noise_floor_basis` (`global_p99`, `per_position`, or `global_p99_fallback`) in
the JSON and as the last three TSV columns; the mode and lower bound are in
`floor_policy`.

Limits of the per-position floor, stated plainly:

- The floor describes agreement between copies, usually from one crystal.
  Different crystals, ligand states, or a zymogen versus a mature enzyme differ
  by more than same-crystal copies do, so the share of positions flagged can be
  large. In one chymotrypsinogen-versus-chymotrypsin test, per-position mode
  flagged 20% of positions with a single-range fit and 48% with a multi-range
  core fit (RMSD lower bound); the flagged count is sensitive to the choice of
  lower bound. Read `noise_floor_threshold_A` and the deviation together, rather
  than treating the flag as a verdict.
- Copies that agree by construction (identical coordinates, or non-crystallographic
  symmetry restraints) give a floor near zero, and the floor is then a lower bound
  of the true uncertainty.
- With only two copies each per-position floor rests on a single pair.
