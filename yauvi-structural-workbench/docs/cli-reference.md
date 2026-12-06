# CLI reference

Generated from each command's own `--help`, so it cannot drift from the code.
Regenerate with `python tools/build_cli_reference.py`.

Common conventions across the scientific modules:

- `yauvi --version` identifies the installed distribution.
- `yauvi analysis types` lists the workflows and their interpretation limits.
- `yauvi analysis inputs --type TYPE` lists accepted input roles and formats.
- `describe` prints the module contract as JSON: inputs, outputs, and the claim ceiling.
- `validate` checks inputs without producing an evidence record.
- `run` performs the analysis and writes a result bundle to `--out`.
- `fetch` resolves registered public sources. Acquisition never adopts a file
  into an analysis automatically, and stays disabled without an explicit
  reference-fetch flag.
- Exit codes: `0` completed, `1` scientifically incomplete, `2` invalid input or
  configuration. `1` is a real result, not a failure to be retried around.

The Region explorer accepts mmCIF coordinates, complete reference JSON and an
optional checksum-bound region declaration. `yauvi example --regions` creates an
offline synthetic demonstration. The evidence commands below preserve original
findings and state replay scope. See [Regions, review and replay](REGION_EXPLORER.md)
for exact inputs and interpretation limits.


| Command | Purpose |
|---|---|
| [`yauvi`](#yauvi) | Structural analysis case store: create, add inputs, validate, run, export. |
| [`structqc`](#structqc) | Coordinate trust: completeness, provenance class, imported validation. |
| [`memorient`](#memorient) | Membrane orientation, receptor placement, local exploration and reviewed preparation. |
| [`state-atlas`](#state-atlas) | Conformational-state resemblance against declared references. |
| [`site-context`](#site-context) | Functional-site roles, cofactors, ligands, and pockets. |
| [`actstate`](#actstate) | Activity-state evidence assembly. |
| [`assembly-context`](#assembly-context) | Biological assembly, stoichiometry, contacts, and burial. |
| [`sf-csa`](#sf-csa) | Structure- and sequence-based functional comparison. |
| [`yauvi-fetch`](#yauvi-fetch) | Registered public-source acquisition and staging. |
| [`structprep`](#structprep) | Coordinate preparation with explicit chain and sequence handling. |
| [`bio-orient`](#bio-orient) | Declared sides, neighbors and scoped availability (experimental). |
| [`dockprep`](#dockprep) | Checksum-bound docking preparation and local execution. |
| [`pose-evidence`](#pose-evidence) | Imported docking poses, clusters, and geometry proxies. |


---

## yauvi

Structural analysis case store: create, add inputs, validate, run, export.

```
usage: yauvi [-h] [--version] [--workspace WORKSPACE]
             {analysis,example,evidence,workbench} ...

Local, evidence-bounded structural protein analysis.

positional arguments:
  {analysis,example,evidence,workbench}
    analysis            Create, validate, run, and export structural analyses.
    example             Create a bundled synthetic StructQC analysis offline.
    evidence            Local source-bound reviews and offline region replay.
    workbench           Serve the loopback-only browser workbench.

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
  --workspace WORKSPACE
                        Local analysis workspace (default: current directory).
```

### `yauvi workbench open`

```
usage: yauvi workbench open [-h] [--host HOST] [--port PORT]
                            [--allow-reference-fetch] [--label LABEL]

options:
  -h, --help            show this help message and exit
  --host HOST
  --port PORT
  --allow-reference-fetch
  --label LABEL         Name shown for this local workspace.
```

### `yauvi workbench serve`

```
usage: yauvi workbench serve [-h] [--host HOST] [--port PORT]
                             [--allow-reference-fetch] [--label LABEL]

options:
  -h, --help            show this help message and exit
  --host HOST
  --port PORT
  --allow-reference-fetch
  --label LABEL         Name shown for this local workspace.
```

### `yauvi example`

```
usage: yauvi example [-h] [--analysis ANALYSIS] [--without-validation]
                     [--regions]

options:
  -h, --help            show this help message and exit
  --analysis ANALYSIS
  --without-validation
  --regions             Create the bundled region/conformer demonstration
                        instead.
```

### `yauvi analysis types`

```
usage: yauvi analysis types [-h]

options:
  -h, --help  show this help message and exit
```

### `yauvi analysis inputs`

```
usage: yauvi analysis inputs [-h] --type
                             {structure_qc,membrane_orientation,conformational_state,functional_site_state,assembly_interface,sf_csa,membrane_surface_placement,membrane_preparation,membrane_result_import,region_explorer,bio_orient,dockprep,pose_evidence,domain_membrane_orientation}

options:
  -h, --help            show this help message and exit
  --type {structure_qc,membrane_orientation,conformational_state,functional_site_state,assembly_interface,sf_csa,membrane_surface_placement,membrane_preparation,membrane_result_import,region_explorer,bio_orient,dockprep,pose_evidence,domain_membrane_orientation}
                        Analysis type from 'analysis types'.
```

### `yauvi analysis create`

```
usage: yauvi analysis create [-h] --analysis ANALYSIS --type
                             {structure_qc,membrane_orientation,conformational_state,functional_site_state,assembly_interface,sf_csa,membrane_surface_placement,membrane_preparation,membrane_result_import,region_explorer,bio_orient,dockprep,pose_evidence,domain_membrane_orientation}
                             --question QUESTION [--subject-id SUBJECT_ID]

options:
  -h, --help            show this help message and exit
  --analysis ANALYSIS   Local case identifier.
  --type {structure_qc,membrane_orientation,conformational_state,functional_site_state,assembly_interface,sf_csa,membrane_surface_placement,membrane_preparation,membrane_result_import,region_explorer,bio_orient,dockprep,pose_evidence,domain_membrane_orientation}
                        Analysis type from 'analysis types'.
  --question QUESTION
  --subject-id SUBJECT_ID
```

### `yauvi analysis add`

```
usage: yauvi analysis add [-h] --analysis ANALYSIS --role ROLE --file FILE

Use 'analysis inputs --type TYPE' to see allowed roles and file formats.

options:
  -h, --help           show this help message and exit
  --analysis ANALYSIS
  --role ROLE
  --file FILE
```

### `yauvi analysis parameters`

```
usage: yauvi analysis parameters [-h] --analysis ANALYSIS --file FILE

options:
  -h, --help           show this help message and exit
  --analysis ANALYSIS
  --file FILE
```

### `yauvi analysis validate`

```
usage: yauvi analysis validate [-h] --analysis ANALYSIS

options:
  -h, --help           show this help message and exit
  --analysis ANALYSIS
```

### `yauvi analysis run`

```
usage: yauvi analysis run [-h] --analysis ANALYSIS

options:
  -h, --help           show this help message and exit
  --analysis ANALYSIS
```

### `yauvi analysis export`

```
usage: yauvi analysis export [-h] --analysis ANALYSIS --out OUT

options:
  -h, --help           show this help message and exit
  --analysis ANALYSIS
  --out OUT
```

### `yauvi evidence review`

```
usage: yauvi evidence review [-h] --case-dir CASE_DIR [--selection SELECTION]
                             --out OUT --record RECORD

options:
  -h, --help            show this help message and exit
  --case-dir CASE_DIR   Self-contained biological case directory.
  --selection SELECTION
                        JSON file with structure_id, model_id, assembly_id and
                        conformer.
  --out OUT
  --record RECORD       Identity-bound adjudication JSON.
```

### `yauvi evidence bundle`

```
usage: yauvi evidence bundle [-h] --case-dir CASE_DIR [--selection SELECTION]
                             --out OUT

options:
  -h, --help            show this help message and exit
  --case-dir CASE_DIR   Self-contained biological case directory.
  --selection SELECTION
                        JSON file with structure_id, model_id, assembly_id and
                        conformer.
  --out OUT
```

### `yauvi evidence replay`

```
usage: yauvi evidence replay [-h] --bundle BUNDLE [--receipt RECEIPT]

options:
  -h, --help         show this help message and exit
  --bundle BUNDLE
  --receipt RECEIPT  Write a new replay receipt; refuses overwriting.
```


---

## structqc

Coordinate trust: completeness, provenance class, imported validation.

```
usage: structqc [-h] [--version] {describe,validate,fetch,run,profile} ...

positional arguments:
  {describe,validate,fetch,run,profile}

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `structqc describe`

```
usage: structqc describe [-h]

options:
  -h, --help  show this help message and exit
```

### `structqc validate`

```
usage: structqc validate [-h] --structure STRUCTURE [--subject-id SUBJECT_ID]
                         [--reference-fasta REFERENCE_FASTA]
                         [--provenance PROVENANCE] [--pae PAE]
                         [--validation-report VALIDATION_REPORT]
                         [--chemical-reference CHEMICAL_REFERENCE]
                         [--require-external-validation] [--model MODEL]
                         [--chain CHAIN] [--per-chain]

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
  --subject-id SUBJECT_ID
  --reference-fasta REFERENCE_FASTA
  --provenance PROVENANCE
  --pae PAE
  --validation-report VALIDATION_REPORT
  --chemical-reference CHEMICAL_REFERENCE
                        local checksum-locked CCD reference manifest
  --require-external-validation
  --model MODEL
  --chain CHAIN
  --per-chain           map the reference sequence to each protein chain
                        separately (one residue map and coverage figure per
                        chain); not with --chain
```

### `structqc fetch`

```
usage: structqc fetch [-h] --plan

options:
  -h, --help  show this help message and exit
  --plan
```

### `structqc run`

```
usage: structqc run [-h] --structure STRUCTURE [--subject-id SUBJECT_ID]
                    [--reference-fasta REFERENCE_FASTA]
                    [--provenance PROVENANCE] [--pae PAE]
                    [--validation-report VALIDATION_REPORT]
                    [--chemical-reference CHEMICAL_REFERENCE]
                    [--require-external-validation] [--model MODEL]
                    [--chain CHAIN] [--per-chain] --out OUT

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
  --subject-id SUBJECT_ID
  --reference-fasta REFERENCE_FASTA
  --provenance PROVENANCE
  --pae PAE
  --validation-report VALIDATION_REPORT
  --chemical-reference CHEMICAL_REFERENCE
                        local checksum-locked CCD reference manifest
  --require-external-validation
  --model MODEL
  --chain CHAIN
  --per-chain           map the reference sequence to each protein chain
                        separately (one residue map and coverage figure per
                        chain); not with --chain
  --out OUT
```

### `structqc profile`

```
usage: structqc profile [-h] --structure STRUCTURE [--model MODEL]
                        [--reference-fasta REFERENCE_FASTA]
                        [--provenance PROVENANCE]
                        [--membrane-class {none,alpha-helical,beta-barrel,unknown}]
                        [--protein-family PROTEIN_FAMILY]
                        [--numbering-scheme NUMBERING_SCHEME]
                        [--signal-peptide-length SIGNAL_PEPTIDE_LENGTH] --out
                        OUT

Describe what kind of structure file this is, without judging it: write
STRUCTURE_PROFILE.json, where each fact is detected from the file, declared by
you, or unknown. Changes no other output.

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
  --model MODEL
  --reference-fasta REFERENCE_FASTA
  --provenance PROVENANCE
                        declared provenance JSON, as for run
  --membrane-class {none,alpha-helical,beta-barrel,unknown}
                        declared, never inferred
  --protein-family PROTEIN_FAMILY
                        declared, never inferred (for example ABL1)
  --numbering-scheme NUMBERING_SCHEME
                        declared numbering scheme of the reference sequence
  --signal-peptide-length SIGNAL_PEPTIDE_LENGTH
                        declared, never inferred
  --out OUT             folder for STRUCTURE_PROFILE.json
```


---

## memorient

Membrane orientation, receptor placement, local exploration and reviewed preparation.

```
usage: memorient [-h] [--version]
                 {result-bundle,md-prepare,build-ecoli-om,lipid-plan,viewer,place-pdb,surface,contexts,describe,orient,domain-orient,run,validate,fetch}
                 ...

``memorient`` command line.

positional arguments:
  {result-bundle,md-prepare,build-ecoli-om,lipid-plan,viewer,place-pdb,surface,contexts,describe,orient,domain-orient,run,validate,fetch}
    result-bundle       copy a verified legacy result to a portable local
                        bundle; no simulation
    md-prepare          solvate and neutralize reviewed inputs, minimize
                        locally; stop before equilibration
    build-ecoli-om      assemble the pinned finite K-12 atomic membrane patch;
                        no MD
    lipid-plan          check explicit-lipid recipe inputs; no packing
    viewer              serve the private loopback membrane studio
    place-pdb           place a local PDB on a supplied surface
    surface             experimental geometric membrane and receptor placement
    contexts            list membrane contexts
    describe            the module interface, or one membrane context if named
    orient              orient a structure and label residues
    domain-orient       domain-aware C-alpha orientation estimate (writes four
                        files)
    run                 common-contract run with deterministic output names
    validate            check an input structure without orienting it
    fetch               what raw files this module needs, and where from

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `memorient contexts`

```
usage: memorient contexts [-h] [--json]

options:
  -h, --help  show this help message and exit
  --json      emit JSON
```

### `memorient describe`

```
usage: memorient describe [-h] [--json] [context]

positional arguments:
  context     context name (see `memorient contexts`)

options:
  -h, --help  show this help message and exit
  --json      emit JSON
```

### `memorient orient`

```
usage: memorient orient [-h] [--context CONTEXT] [--chain CHAIN]
                        [--topology-evidence TOPOLOGY_EVIDENCE]
                        [--out-json OUT_JSON] [--out-pdb OUT_PDB]
                        [--out-viz OUT_VIZ] [--out-pymol OUT_PYMOL]
                        [--out-html OUT_HTML] [--max-rows MAX_ROWS]
                        pdb

positional arguments:
  pdb                   path to a PDB or mmCIF file

options:
  -h, --help            show this help message and exit
  --context CONTEXT, -c CONTEXT
                        membrane context (default: gram_negative_om)
  --chain CHAIN         restrict to one chain id
  --topology-evidence TOPOLOGY_EVIDENCE
                        checksum-bound transmembrane-span JSON
  --out-json OUT_JSON   write full result JSON here
  --out-pdb OUT_PDB     write oriented PDB here
  --out-viz OUT_VIZ     write 3Dmol display JSON here
  --out-pymol OUT_PYMOL
                        write PyMOL .pml script here
  --out-html OUT_HTML   write self-contained 3Dmol.js HTML viewer here
  --max-rows MAX_ROWS   max residue rows to print (0 = all)
```

### `memorient run`

```
usage: memorient run [-h] --structure STRUCTURE [--context CONTEXT]
                     [--chain CHAIN] [--topology-evidence TOPOLOGY_EVIDENCE]
                     --out OUT

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
                        path to a PDB or mmCIF file
  --context CONTEXT, -c CONTEXT
  --chain CHAIN
  --topology-evidence TOPOLOGY_EVIDENCE
  --out OUT
```

### `memorient validate`

```
usage: memorient validate [-h] [--chain CHAIN] pdb

positional arguments:
  pdb            path to a PDB or mmCIF file

options:
  -h, --help     show this help message and exit
  --chain CHAIN  restrict to one chain id
```

### `memorient fetch`

```
usage: memorient fetch [-h] [--plan]

options:
  -h, --help  show this help message and exit
  --plan      print the declared sources only
```

### `memorient surface`

```
usage: memorient surface [-h] --spec SPEC --out OUT

options:
  -h, --help   show this help message and exit
  --spec SPEC  local memorient.surface.v1 JSON
  --out OUT    new output JSON; refuses overwrite
```

### `memorient viewer`

```
usage: memorient viewer [-h] [--port PORT] [--cache CACHE]
                        [--manifest MANIFEST]

options:
  -h, --help           show this help message and exit
  --port PORT
  --cache CACHE        explicit local checksum-addressed catalogue coordinate
                       cache
  --manifest MANIFEST  portable MEMBRANE_RUN.json to inspect
```

### `memorient place-pdb`

```
usage: memorient place-pdb [-h] --pdb PDB --spec SPEC --out OUT

options:
  -h, --help   show this help message and exit
  --pdb PDB
  --spec SPEC  JSON surface and placement objects
  --out OUT    new scene JSON including placed PDB
```

### `memorient lipid-plan`

```
usage: memorient lipid-plan [-h] --spec SPEC --out OUT

options:
  -h, --help   show this help message and exit
  --spec SPEC
  --out OUT
```

### `memorient build-ecoli-om`

```
usage: memorient build-ecoli-om [-h] --out OUT

options:
  -h, --help  show this help message and exit
  --out OUT   new output directory; refuses overwrite
```

### `memorient md-prepare`

```
usage: memorient md-prepare [-h] --profile PROFILE --out OUT [--gmx GMX]
                            [--threads THREADS]

options:
  -h, --help         show this help message and exit
  --profile PROFILE  source-bound local JSON profile
  --out OUT          new output directory
  --gmx GMX
  --threads THREADS
```

### `memorient result-bundle`

```
usage: memorient result-bundle [-h] --run RUN --display DISPLAY --out OUT

options:
  -h, --help         show this help message and exit
  --run RUN
  --display DISPLAY
  --out OUT
```

### `memorient domain-orient`

```
usage: memorient domain-orient [-h] --out OUT [--chain CHAIN] [--half HALF]
                               [--skip-n SKIP_N]
                               pdb

positional arguments:
  pdb              path to a local PDB file (first model is used)

options:
  -h, --help       show this help message and exit
  --out OUT        new folder for the output files (must not exist)
  --chain CHAIN    restrict to one chain id
  --half HALF      membrane half-thickness in A (default: method's own)
  --skip-n SKIP_N  leading residues to ignore for the side vote (e.g. a signal
                   peptide)
```


---

## state-atlas

Conformational-state resemblance against declared references.

```
usage: state-atlas [-h] [--version] {describe,fetch,validate,run} ...

positional arguments:
  {describe,fetch,validate,run}

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `state-atlas describe`

```
usage: state-atlas describe [-h]

options:
  -h, --help  show this help message and exit
```

### `state-atlas fetch`

```
usage: state-atlas fetch [-h] --plan

options:
  -h, --help  show this help message and exit
  --plan
```

### `state-atlas validate`

```
usage: state-atlas validate [-h] --reference-set REFERENCE_SET
                            [--alignment-map ALIGNMENT_MAP]

options:
  -h, --help            show this help message and exit
  --reference-set REFERENCE_SET
  --alignment-map ALIGNMENT_MAP
```

### `state-atlas run`

```
usage: state-atlas run [-h] --manifest MANIFEST --reference-set REFERENCE_SET
                       [--alignment-map ALIGNMENT_MAP] [--structure STRUCTURE]
                       [--topology TOPOLOGY] [--trajectory TRAJECTORY]
                       [--chain CHAIN] [--selection SELECTION]
                       [--stride STRIDE] [--pbc {none,unwrap}]
                       [--cluster-cutoff-A CLUSTER_CUTOFF_A]
                       [--collective-variables COLLECTIVE_VARIABLES] --out OUT

options:
  -h, --help            show this help message and exit
  --manifest MANIFEST
  --reference-set REFERENCE_SET
  --alignment-map ALIGNMENT_MAP
  --structure STRUCTURE
  --topology TOPOLOGY
  --trajectory TRAJECTORY
  --chain CHAIN
  --selection SELECTION
  --stride STRIDE
  --pbc {none,unwrap}
  --cluster-cutoff-A CLUSTER_CUTOFF_A
  --collective-variables COLLECTIVE_VARIABLES
  --out OUT
```


---

## site-context

Functional-site roles, cofactors, ligands, and pockets.

```
usage: site-context [-h] [--version] {describe,fetch,validate,run} ...

positional arguments:
  {describe,fetch,validate,run}

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `site-context describe`

```
usage: site-context describe [-h]

options:
  -h, --help  show this help message and exit
```

### `site-context fetch`

```
usage: site-context fetch [-h] --plan

options:
  -h, --help  show this help message and exit
  --plan
```

### `site-context validate`

```
usage: site-context validate [-h] --manifest MANIFEST --structure STRUCTURE
                             --annotations ANNOTATIONS
                             [--component-map COMPONENT_MAP]
                             [--pocket-result POCKET_RESULT]

options:
  -h, --help            show this help message and exit
  --manifest MANIFEST
  --structure STRUCTURE
  --annotations ANNOTATIONS
  --component-map COMPONENT_MAP
  --pocket-result POCKET_RESULT
```

### `site-context run`

```
usage: site-context run [-h] --manifest MANIFEST --structure STRUCTURE
                        --annotations ANNOTATIONS
                        [--component-map COMPONENT_MAP]
                        [--pocket-result POCKET_RESULT] --out OUT

options:
  -h, --help            show this help message and exit
  --manifest MANIFEST
  --structure STRUCTURE
  --annotations ANNOTATIONS
  --component-map COMPONENT_MAP
  --pocket-result POCKET_RESULT
  --out OUT
```


---

## actstate

Activity-state evidence assembly.

```
usage: actstate [-h] [--version] {run,validate,describe,fetch} ...

Classify whether evidence supports a protein being in a working state.

positional arguments:
  {run,validate,describe,fetch}
    run                 assess every protein and write the results
    validate            check inputs without running
    describe            print the machine-readable IO contract
    fetch               plan the raw files this module needs

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `actstate describe`

```
usage: actstate describe [-h]

options:
  -h, --help  show this help message and exit
```

### `actstate fetch`

```
usage: actstate fetch [-h] [--plan]

options:
  -h, --help  show this help message and exit
  --plan      print the declared sources only
```

### `actstate validate`

```
usage: actstate validate [-h] [--in INPUT] [--annotation ANNOTATION]
                         [--fasta FASTA] [--structures STRUCTURES]

options:
  -h, --help            show this help message and exit
  --in INPUT            input directory, or an annotation table
  --annotation ANNOTATION
                        UniProt-style annotation TSV/CSV
  --fasta FASTA         sequences, if not in the annotation table
  --structures STRUCTURES
                        directory of PDB/mmCIF files
```

### `actstate run`

```
usage: actstate run [-h] [--in INPUT] [--annotation ANNOTATION]
                    [--fasta FASTA] [--structures STRUCTURES] --out OUTPUT
                    [--chain CHAIN] [--fold-state FOLD_STATE]
                    [--expected-residues EXPECTED_RESIDUES]
                    [--reference-comparison REFERENCE_COMPARISON]
                    [--max-separation MAX_SEPARATION]

options:
  -h, --help            show this help message and exit
  --in INPUT            input directory, or an annotation table
  --annotation ANNOTATION
                        UniProt-style annotation TSV/CSV
  --fasta FASTA         sequences, if not in the annotation table
  --structures STRUCTURES
                        directory of PDB/mmCIF files
  --out OUTPUT          output directory
  --chain CHAIN         restrict geometry to one chain
  --fold-state FOLD_STATE
                        JSON of fold_state records, keyed by accession
  --expected-residues EXPECTED_RESIDUES
                        JSON of expected catalytic residues, keyed by
                        accession then position. Required to reach
                        active_site_disrupted.
  --reference-comparison REFERENCE_COMPARISON
                        JSON of reference-state comparisons, keyed by
                        accession
  --max-separation MAX_SEPARATION
                        active-site cluster bound in angstrom (default 16.0)
```


---

## assembly-context

Biological assembly, stoichiometry, contacts, and burial.

```
usage: assembly-context [-h] [--version] {describe,fetch,validate,run} ...

positional arguments:
  {describe,fetch,validate,run}

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `assembly-context describe`

```
usage: assembly-context describe [-h]

options:
  -h, --help  show this help message and exit
```

### `assembly-context fetch`

```
usage: assembly-context fetch [-h] --plan

options:
  -h, --help  show this help message and exit
  --plan
```

### `assembly-context validate`

```
usage: assembly-context validate [-h] --manifest MANIFEST --isolated ISOLATED
                                 --assembly ASSEMBLY --subject-chain
                                 SUBJECT_CHAIN --relationship
                                 {exact_protein,homolog_assembly,architecture_analogy,unresolved}
                                 [--reference-id REFERENCE_ID]
                                 [--assembly-id ASSEMBLY_ID]
                                 [--expected-chains EXPECTED_CHAINS]

options:
  -h, --help            show this help message and exit
  --manifest MANIFEST
  --isolated ISOLATED
  --assembly ASSEMBLY
  --subject-chain SUBJECT_CHAIN
  --relationship {exact_protein,homolog_assembly,architecture_analogy,unresolved}
  --reference-id REFERENCE_ID
  --assembly-id ASSEMBLY_ID
  --expected-chains EXPECTED_CHAINS
                        comma-separated chain ids
```

### `assembly-context run`

```
usage: assembly-context run [-h] --manifest MANIFEST --isolated ISOLATED
                            --assembly ASSEMBLY --subject-chain SUBJECT_CHAIN
                            --relationship
                            {exact_protein,homolog_assembly,architecture_analogy,unresolved}
                            [--reference-id REFERENCE_ID]
                            [--assembly-id ASSEMBLY_ID]
                            [--expected-chains EXPECTED_CHAINS] --out OUT

options:
  -h, --help            show this help message and exit
  --manifest MANIFEST
  --isolated ISOLATED
  --assembly ASSEMBLY
  --subject-chain SUBJECT_CHAIN
  --relationship {exact_protein,homolog_assembly,architecture_analogy,unresolved}
  --reference-id REFERENCE_ID
  --assembly-id ASSEMBLY_ID
  --expected-chains EXPECTED_CHAINS
                        comma-separated chain ids
  --out OUT
```


---

## sf-csa

Structure- and sequence-based functional comparison.

```
usage: sf-csa [-h] [--version]
              {run,verify,build-manifests,describe,validate,fetch} ...

Structure-Function Comparative Species Analysis

positional arguments:
  {run,verify,build-manifests,describe,validate,fetch}
    run                 run the comparison and write a release
    verify              audit an existing release
    build-manifests     build checksum-pinned manifests from a campaign spec
    describe            print the machine-readable IO contract
    validate            check the manifests without running
    fetch               what raw files this module needs, and where from

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `sf-csa describe`

```
usage: sf-csa describe [-h]

options:
  -h, --help  show this help message and exit
```

### `sf-csa validate`

```
usage: sf-csa validate [-h] --queries QUERIES --databases DATABASES

options:
  -h, --help            show this help message and exit
  --queries QUERIES
  --databases DATABASES
```

### `sf-csa fetch`

```
usage: sf-csa fetch [-h] [--plan]

options:
  -h, --help  show this help message and exit
  --plan      print the declared sources only
```

### `sf-csa run`

```
usage: sf-csa run [-h] --queries QUERIES --databases DATABASES --output OUTPUT

options:
  -h, --help            show this help message and exit
  --queries QUERIES
  --databases DATABASES
  --output OUTPUT
```

### `sf-csa verify`

```
usage: sf-csa verify [-h] --output OUTPUT --databases DATABASES

options:
  -h, --help            show this help message and exit
  --output OUTPUT
  --databases DATABASES
```

### `sf-csa build-manifests`

```
usage: sf-csa build-manifests [-h] --spec SPEC --out OUT

options:
  -h, --help   show this help message and exit
  --spec SPEC  campaign spec JSON
  --out OUT    directory to write the manifests into
```


---

## yauvi-fetch

Registered public-source acquisition and staging.

```
usage: yauvi-fetch [-h] [--version] [--registry REGISTRY] [--cache CACHE]
                   {plan,get,stage,verify,where,sources} ...

Plan, acquire, and verify the raw input files a module declares.

positional arguments:
  {plan,get,stage,verify,where,sources}
    plan                report what a module needs and what is present
    get                 retrieve the sources policy permits
    stage               adopt a file you acquired by hand
    verify              re-hash cached files against their manifests
    where               print the cached path for a source
    sources             list the declared registry

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
  --registry REGISTRY   path to a registry YAML (default: the public
                        structural registry inside this package)
  --cache CACHE         source cache directory (default:
                        ~/.cache/yauvi/sources)
```

### `yauvi-fetch sources`

```
usage: yauvi-fetch sources [-h] [--channel CHANNEL] [--json]

options:
  -h, --help         show this help message and exit
  --channel CHANNEL  filter by channel, e.g. localization
  --json
```

### `yauvi-fetch plan`

```
usage: yauvi-fetch plan [-h] --for MODULE [--manifest MANIFEST] [--json] [-v]

options:
  -h, --help           show this help message and exit
  --for MODULE         module id, e.g. structqc
  --manifest MANIFEST  explicit path to the module's sources.yaml
  --json               machine-readable output
  -v, --verbose
```

### `yauvi-fetch get`

```
usage: yauvi-fetch get [-h] --for MODULE [--manifest MANIFEST]
                       [--source-id SOURCE_ID] [--arg SOURCE_ID=VALUE]
                       [--run-dir RUN_DIR] [--no-probe]

options:
  -h, --help            show this help message and exit
  --for MODULE          module id, e.g. structqc
  --manifest MANIFEST   explicit path to the module's sources.yaml
  --source-id SOURCE_ID
                        fetch only this source
  --arg SOURCE_ID=VALUE
                        identifier for a source that needs one, e.g.
                        uniprot_proteomes=UP000005640
  --run-dir RUN_DIR     append acquisitions to this platform run ledger
  --no-probe            skip the up-front reachability check and attempt every
                        retrieval
```

### `yauvi-fetch stage`

```
usage: yauvi-fetch stage [-h] [--note NOTE] [--run-dir RUN_DIR] source_id path

positional arguments:
  source_id
  path

options:
  -h, --help         show this help message and exit
  --note NOTE        how it was obtained
  --run-dir RUN_DIR
```

### `yauvi-fetch verify`

```
usage: yauvi-fetch verify [-h] [--source-id SOURCE_ID] [-v]

options:
  -h, --help            show this help message and exit
  --source-id SOURCE_ID
  -v, --verbose
```

### `yauvi-fetch where`

```
usage: yauvi-fetch where [-h] source_id

positional arguments:
  source_id

options:
  -h, --help  show this help message and exit
```


---

## structprep

Coordinate preparation with explicit chain and sequence handling.

```
usage: structprep [-h] [--version] {describe,classes,validate,run} ...

Structure preparation

positional arguments:
  {describe,classes,validate,run}
    describe            print the machine-readable IO contract
    classes             print the component classification table
    validate            check inputs without writing
    run                 prepare the structure

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `structprep describe`

```
usage: structprep describe [-h]

options:
  -h, --help  show this help message and exit
```

### `structprep classes`

```
usage: structprep classes [-h]

options:
  -h, --help  show this help message and exit
```

### `structprep validate`

```
usage: structprep validate [-h] --structure STRUCTURE [--policy POLICY]
                           [--keep KEEP] [--drop DROP] [--chains CHAINS]
                           [--altloc ALTLOC] [--no-flatten]
                           [--allow-contacting]

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
  --policy POLICY       JSON policy file
  --keep KEEP           residue name always retained. Repeatable.
  --drop DROP           residue name always removed, overriding contact
                        protection.
  --chains CHAINS       comma-separated chains to retain
  --altloc ALTLOC       alternate location to keep (default A)
  --no-flatten          do not give assembly MODEL copies unique chain ids
  --allow-contacting    remove classed components even when they touch the
                        polymer
```

### `structprep run`

```
usage: structprep run [-h] --structure STRUCTURE [--policy POLICY]
                      [--keep KEEP] [--drop DROP] [--chains CHAINS]
                      [--altloc ALTLOC] [--no-flatten] [--allow-contacting]
                      --out OUT

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
  --policy POLICY       JSON policy file
  --keep KEEP           residue name always retained. Repeatable.
  --drop DROP           residue name always removed, overriding contact
                        protection.
  --chains CHAINS       comma-separated chains to retain
  --altloc ALTLOC       alternate location to keep (default A)
  --no-flatten          do not give assembly MODEL copies unique chain ids
  --allow-contacting    remove classed components even when they touch the
                        polymer
  --out OUT
```


---

## bio-orient

Declared sides, neighbors and scoped availability (experimental).

```
usage: bio-orient [-h] [--version] {describe,validate,run} ...

positional arguments:
  {describe,validate,run}

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `bio-orient describe`

```
usage: bio-orient describe [-h] [--structure STRUCTURE] [--model MODEL]
                           [--assembly-id ASSEMBLY_ID]

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
                        include exact scope and a patch declaration starter
  --model MODEL
  --assembly-id ASSEMBLY_ID
```

### `bio-orient validate`

```
usage: bio-orient validate [-h] --structure STRUCTURE --patch-declaration
                           PATCH_DECLARATION [--model MODEL]
                           [--assembly-id ASSEMBLY_ID]
                           [--chemical-reference CHEMICAL_REFERENCE]
                           [--topology-evidence TOPOLOGY_EVIDENCE]
                           [--evidence EVIDENCE]

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
  --patch-declaration PATCH_DECLARATION
  --model MODEL
  --assembly-id ASSEMBLY_ID
  --chemical-reference CHEMICAL_REFERENCE
  --topology-evidence TOPOLOGY_EVIDENCE
  --evidence EVIDENCE
```

### `bio-orient run`

```
usage: bio-orient run [-h] --structure STRUCTURE --patch-declaration
                      PATCH_DECLARATION [--model MODEL]
                      [--assembly-id ASSEMBLY_ID]
                      [--chemical-reference CHEMICAL_REFERENCE]
                      [--topology-evidence TOPOLOGY_EVIDENCE]
                      [--evidence EVIDENCE] --out OUT

options:
  -h, --help            show this help message and exit
  --structure STRUCTURE
  --patch-declaration PATCH_DECLARATION
  --model MODEL
  --assembly-id ASSEMBLY_ID
  --chemical-reference CHEMICAL_REFERENCE
  --topology-evidence TOPOLOGY_EVIDENCE
  --evidence EVIDENCE
  --out OUT
```


---

## dockprep

Checksum-bound docking preparation and local execution.

```
usage: dockprep [-h] [--version] {describe,fetch,validate,run,execute} ...

positional arguments:
  {describe,fetch,validate,run,execute}

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `dockprep describe`

```
usage: dockprep describe [-h]

options:
  -h, --help  show this help message and exit
```

### `dockprep validate`

```
usage: dockprep validate [-h] --config CONFIG

options:
  -h, --help       show this help message and exit
  --config CONFIG
```

### `dockprep fetch`

```
usage: dockprep fetch [-h] --plan

options:
  -h, --help  show this help message and exit
  --plan
```

### `dockprep run`

```
usage: dockprep run [-h] --config CONFIG --out OUT

options:
  -h, --help       show this help message and exit
  --config CONFIG
  --out OUT
```

### `dockprep execute`

```
usage: dockprep execute [-h] --job JOB --out OUT

options:
  -h, --help  show this help message and exit
  --job JOB
  --out OUT
```


---

## pose-evidence

Imported docking poses, clusters, and geometry proxies.

```
usage: pose-evidence [-h] [--version] {describe,fetch,validate,run} ...

positional arguments:
  {describe,fetch,validate,run}

options:
  -h, --help            show this help message and exit
  --version             show program's version number and exit
```

### `pose-evidence describe`

```
usage: pose-evidence describe [-h]

options:
  -h, --help  show this help message and exit
```

### `pose-evidence validate`

```
usage: pose-evidence validate [-h] --config CONFIG

options:
  -h, --help       show this help message and exit
  --config CONFIG
```

### `pose-evidence fetch`

```
usage: pose-evidence fetch [-h] --plan

options:
  -h, --help  show this help message and exit
  --plan
```

### `pose-evidence run`

```
usage: pose-evidence run [-h] --config CONFIG --out OUT

options:
  -h, --help       show this help message and exit
  --config CONFIG
  --out OUT
```
