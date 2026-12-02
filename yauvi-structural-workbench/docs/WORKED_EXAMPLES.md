# Worked examples: 60 runs on public structures

> **Software checks do not prove biology.** These examples document usage, not accuracy. Nothing here is a qualification result, a benchmark score or evidence of research use.

*This page is generated. Do not edit it by hand; the counts below are computed from the example records.*

## What this page is

For each of the six workflows the paper covers, 10 well-known public structures were run through the engine's own command line, on 2026-12-01. Each entry below names the protein, its organism, its UniProt accession and PDB entry, the outcome (including the failure), the card's one-line result and its stated limits, and the command, rewritten to the public package commands. The structure files are not included: download each entry from the PDB and supply the files the placeholders name.

## Counts (computed from the example records)

**60 examples; 59 ran; 1 failed.** The failed example (quality-05) never started: the input could not be obtained, so no engine fault is involved.

| Workflow | Engine (version) | Examples | Ran | Failed | Exit codes | Structure methods |
|---|---|---|---|---|---|---|
| Structure provenance and coordinate quality | StructQC (0.1.0) | 10 | 9 | 1 | 0: 8, 1: 1, none: 1 | NMR 1, X-ray 7, cryo-EM 1, predicted model 1 |
| Membrane orientation | Membrane Orientor (memorient) (0.3.0) | 10 | 10 | 0 | 0: 7, 1: 3 | NMR 1, X-ray 9 |
| Conformational resemblance | StateAtlas (0.2.0) | 10 | 10 | 0 | 0: 10 | NMR 1, X-ray 19 |
| Functional-site context | SiteContext (0.1.0) | 10 | 10 | 0 | 0: 10 | X-ray 10 |
| Biological assembly and interfaces | AssemblyContext (0.1.0) | 10 | 10 | 0 | 0: 10 | X-ray 10 |
| Structure and sequence comparison | SF-CSA (1.1.0) | 10 | 10 | 0 | 0: 10 | X-ray 20 |
| **All six** | | **60** | **59** | **1** | | |

The examples use 70 distinct PDB entries. 5 of them (1BTL, 1BXW, 1D3Z, 2OMF, 4HHB) are also records of the qualification panels, so the examples are not an independent test set.

An exit code other than 0 is not always a fault: each such case says why in its entry (for example, an engine's code for "result written, sides unresolved").

## What these examples are not

- **Not qualification and not accuracy.** No example has a gate or a reference answer that the engine was scored against. Qualification is recorded separately in [Qualification v2](../../evidence/benchmarks/qualification-v2/README.md).
- **State Atlas is qualified only for its ABL-family panel.** 10 of its 10 examples were run with `--prototype-scope`, which labels every result prototype output.
- **Membrane orientation is research-only and non-blocking** in this repository's qualification; its examples compare with the OPM database only as a display, and OPM is itself a computed reference.
- **Not research use and not independent.** The examples were chosen and run by AI-assistant sessions under the author's direction, and the author's review of the records is pending. The proteins are well known, not a systematic sample.
- **Not a protein-type coverage claim.** 10 well-known proteins per workflow are not a benchmark stratum.

## How to read the commands

Each command uses only commands from the public packages (`structqc`, `memorient`, `state-atlas`, `site-context`, `assembly-context`, `sf-csa`) plus, for functional-site examples, the third-party `fpocket`. Placeholders in angle brackets stand for files you download or prepare yourself; no file path from the original runs is given. Comment lines starting with `#` mark a small preparation step that is not part of the public packages. Install instructions are in [install.md](install.md).

## Structure provenance and coordinate quality (StructQC 0.1.0): 10 examples

9 ran and 1 failed.

### quality-01 — A very sharp X-ray model: hen egg-white lysozyme

- **Engine:** StructQC, version 0.1.0
- **Organism:** Chicken (Gallus gallus) — not a microbe
- **Protein:** Lysozyme C (LYZ); UniProt [P00698](https://www.uniprot.org/uniprotkb/P00698)
- **Structure:** PDB [2VB1](https://www.rcsb.org/structure/2VB1) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 129 residues of the mature protein are there with no breaks, and 57 of them were modelled in more than one position. The file counts from 1 but UniProt counts from the start of the precursor, so file residue 1 is UniProt position 19; the first 18 positions are the signal peptide (a delivery tag that is cut off).
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked).

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --out <output folder>
```

### quality-02 — A blurry X-ray model with missing stretches: the AcrB drug pump

- **Engine:** StructQC, version 0.1.0
- **Organism:** Escherichia coli (strain note: The PDB entry records the species only; the UniProt reference sequence is strain K-12)
- **Protein:** Multidrug efflux pump subunit AcrB (acrB); UniProt [P31224](https://www.uniprot.org/uniprotkb/P31224)
- **Structure:** PDB [1IWG](https://www.rcsb.org/structure/1IWG) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** StructQC found coordinates for 1006 of 1049 residues and 3 breaks in the chain. 43 positions are absent (both ends and three internal stretches), so a question about those parts cannot be answered from this file.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). The paper describes AcrB as a three-part assembly; this file holds one chain and StructQC did not build the other two.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --out <output folder>
```

### quality-03 — A cryo-EM model, one chain of four: beta-galactosidase

- **Engine:** StructQC, version 0.1.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Beta-galactosidase (lacZ); UniProt [P00722](https://www.uniprot.org/uniprotkb/P00722)
- **Structure:** PDB [5A1A](https://www.rcsb.org/structure/5A1A) — Electron microscopy (cryo-EM, single particle)
- **Status:** ran, exit code 0
- **Result:** Chain A covers 1022 of 1024 positions with no breaks. The file residue numbers are one less than UniProt numbers (file residue 2 is UniProt position 3). The file also holds chains B, C and D, which this run did not read.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). StructQC does not read the electron-microscope map, so it cannot say how well any region is supported by it.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --out <output folder>
```

### quality-04 — An NMR model with ten versions: human ubiquitin

- **Engine:** StructQC, version 0.1.0
- **Organism:** Human (Homo sapiens) — not a microbe
- **Protein:** Ubiquitin (encoded in repeats by polyubiquitin-C) (UBC); UniProt [P0CG48](https://www.uniprot.org/uniprotkb/P0CG48)
- **Structure:** PDB [1D3Z](https://www.rcsb.org/structure/1D3Z) — Solution NMR
- **Status:** ran, exit code 0
- **Result:** The file holds 10 versions and this run read only the first. All 76 residues match, but coverage reads 0.110949 because the reference, polyubiquitin-C, is one long chain of repeated ubiquitin copies: low coverage here does not mean the model is incomplete.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). The other nine versions were not read, so nothing here says how much they differ. StructQC also reports the file's B-factor column without saying what that column means for an NMR entry.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --model 0 --chain A --out <output folder>
```

### quality-05 — A predicted model with unsure regions: human p53 (not run, download refused)

- **Engine:** StructQC, version 0.1.0
- **Organism:** Human (Homo sapiens) — not a microbe
- **Protein:** Cellular tumor antigen p53 (TP53); UniProt [P04637](https://www.uniprot.org/uniprotkb/P04637)
- **Structure:** AlphaFold DB AF-P04637-F1 — Computer prediction (AlphaFold Monomer v2.0), not an experiment (not retrieved)
- **Status:** failed, no exit code (the engine never started) — HTTP 403 Forbidden for both https://alphafold.ebi.ac.uk/files/AF-P04637-F1-model_v6.cif and the matching predicted_aligned_error file on 2026-12-01.
- **Result:** StructQC was not run: AlphaFold DB refused to send the model file to this session.
- **Limits:** Nothing about the coordinates was checked: no file, no residue mapping, no per-residue confidence, no pair-error (PAE) table.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --pae <PAE file> --chain A --out <output folder>
```

### quality-06 — Picking one chain from a four-chain file: human haemoglobin

- **Engine:** StructQC, version 0.1.0
- **Organism:** Human (Homo sapiens) — not a microbe
- **Protein:** Haemoglobin subunit alpha (HBA1); UniProt [P69905](https://www.uniprot.org/uniprotkb/P69905)
- **Structure:** PDB [4HHB](https://www.rcsb.org/structure/4HHB) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** With chain A named, 141 residues match the alpha chain; only the starting methionine, which the cell removes, is missing. StructQC also warned that the header mentions the predictor 'Chai'. That is a false alarm already written down in the engine's notes: the word CHAIN in a header sets it off.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). Chains B, C and D, the haem groups and the contacts between chains were not assessed.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --out <output folder>
```

### quality-07 — A hole where the glowing centre is: green fluorescent protein

- **Engine:** StructQC, version 0.1.0
- **Organism:** Aequorea victoria (a jellyfish) — not a microbe
- **Protein:** Green fluorescent protein (GFP); UniProt [P42212](https://www.uniprot.org/uniprotkb/P42212)
- **Structure:** PDB [1EMA](https://www.rcsb.org/structure/1EMA) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** StructQC left the glowing centre (file component CRO, standing for positions 65–67) out of the residue list without a warning, and counted the gap as one chain break. For a question about the chromophore, this residue list is not enough. It also shows one letter differing from UniProt (position 80); the published structure is of a variant with a changed residue at 65, which this run could not see.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). Leaving out modified residues other than five named kinds is a limit already written in the engine's README.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --out <output folder>
```

### quality-08 — No origin declared: Bacillus subtilis lipase A

- **Engine:** StructQC, version 0.1.0
- **Organism:** Bacillus subtilis (strain note: The PDB entry records the species; the UniProt reference sequence is strain 168)
- **Protein:** Lipase EstA (lipase A in the structure's paper) (estA); UniProt [P37957](https://www.uniprot.org/uniprotkb/P37957)
- **Structure:** PDB [1I6W](https://www.rcsb.org/structure/1I6W) — X-ray diffraction
- **Status:** ran, exit code 1
- **Why that exit code:** Exit code 1 is expected here: no provenance file was given on purpose.
- **Result:** StructQC recorded the origin as 'unknown' and ended with exit code 1, its signal for 'evidence incomplete', while still writing all its output. Chain A matches UniProt positions 34–212; positions 1–31 are the signal peptide (a delivery tag that is cut off), and 32–33 are also absent from the model.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). Chain B was not read.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --chain A --out <output folder>
```

### quality-09 — The trap of not naming a chain: CAP protein bound to DNA

- **Engine:** StructQC, version 0.1.0
- **Organism:** Escherichia coli (strain note: The PDB entry records the species only; the UniProt reference sequence is strain K-12)
- **Protein:** cAMP-activated transcription regulator CRP (also called CAP) (crp); UniProt [P0ACJ8](https://www.uniprot.org/uniprotkb/P0ACJ8)
- **Structure:** PDB [1CGP](https://www.rcsb.org/structure/1CGP) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Without a chain choice the headline coverage reads 0.980952, yet only 9 of chain A's 197 residues were matched, and those to the wrong end of the sequence. Re-run with one map per chain (--per-chain), each protein chain matches 197 of 210 positions exactly. StructQC did warn about this, and it left the DNA strands out of the protein sequence.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). Protein–DNA contacts were not assessed. The engine's README says per-chain mode has been software-tested on synthetic structures only.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --out <output folder>
```

### quality-10 — Adding an outside quality report: maltose-binding protein

- **Engine:** StructQC, version 0.1.0
- **Organism:** Escherichia coli (strain note: The PDB entry records the species only; the UniProt reference sequence is strain K-12)
- **Protein:** Maltose-binding protein (malE); UniProt [P0AEX9](https://www.uniprot.org/uniprotkb/P0AEX9)
- **Structure:** PDB [1OMP](https://www.rcsb.org/structure/1OMP) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** The 370 residues of the mature protein are all there. StructQC imported the outside quality numbers but marked them 'unverified': the report names the same PDB entry, yet nothing proves it was made from these exact bytes. These numbers are the report's, not StructQC's.
- **Limits:** StructQC does not say whether the shape is correct, native or active, and it does not recompute resolution, R-factors or geometry scores. Handedness (chirality) checks were not evaluated: no chemical reference file was supplied (the engine reports 'partial' with 0 centres checked). The paper describes this as the sugar-free form of the protein, so it should not be read as the sugar-bound shape.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --validation-report <validation report file> --out <output folder>
```

## Membrane orientation (Membrane Orientor (memorient) 0.3.0): 10 examples

10 ran and 0 failed. Membrane class declared per example: alpha-helical 7, beta-barrel 3.

### membrane-01 — A water-filled pore in E. coli's outer wall (OmpF)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Outer membrane porin F (ompF); UniProt [P02931](https://www.uniprot.org/uniprotkb/P02931)
- **Structure:** PDB [2OMF](https://www.rcsb.org/structure/2OMF) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** The engine laid a flat membrane slab about 25.7 Å thick across the protein (OPM gives 24.0 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 7.2 degrees away from OPM's. It also decided which face is outward; 113 of 113 amino acids lying outside the slab are on the face UniProt names. The engine chose the outward face from the barrel's loop pattern and chain ends.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. The engine's README calls its barrel placement experimental: on its own test set 5 of 16 cases came within its 2-degree limit of OPM. Only one of the three copies that make up the natural pore was placed; the surfaces where the copies touch each other were treated as if they faced lipid.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context gram_negative_om --chain A --membrane-class beta-barrel --coordinate-provenance experimental --out <output folder>
```

### membrane-02 — A small barrel anchor in E. coli's outer membrane (OmpA)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Escherichia coli (strain note: K-12 (UniProt record); the crystallised gene came from BL21(DE3) according to the structure file)
- **Protein:** Outer membrane protein A (membrane part only) (ompA); UniProt [P0A910](https://www.uniprot.org/uniprotkb/P0A910)
- **Structure:** PDB [1BXW](https://www.rcsb.org/structure/1BXW) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** The engine laid a flat membrane slab about 24.6 Å thick across the protein (OPM gives 25.4 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 7.5 degrees away from OPM's. It also decided which face is outward; 81 of 81 amino acids lying outside the slab are on the face UniProt names. The engine chose the outward face from the barrel's loop pattern and chain ends.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. The engine's README calls its barrel placement experimental: on its own test set 5 of 16 cases came within its 2-degree limit of OPM. The structure covers only the membrane barrel; the rest of the protein, which sits in the space under the outer membrane, is absent. The crystallised protein carries three engineered changes.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context gram_negative_om --chain A --membrane-class beta-barrel --coordinate-provenance experimental --out <output folder>
```

### membrane-03 — E. coli's iron-uptake gate (FhuA)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Escherichia coli (strain note: K-12 (UniProt record); the structure file states no strain)
- **Protein:** Ferrichrome outer membrane transporter FhuA (fhuA); UniProt [P06971](https://www.uniprot.org/uniprotkb/P06971)
- **Structure:** PDB [1BY3](https://www.rcsb.org/structure/1BY3) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** The engine laid a flat membrane slab about 25.3 Å thick across the protein (OPM gives 24.7 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 3.4 degrees away from OPM's. It also decided which face is outward; 326 of 371 amino acids lying outside the slab are on the face UniProt names. The engine chose the outward face from the barrel's loop pattern and chain ends. The mismatches have one explanation: 45 of the 45 are in the 'plug', a part that the paper places inside the barrel, while UniProt labels that whole stretch periplasmic.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. The engine's README calls its barrel placement experimental: on its own test set 5 of 16 cases came within its 2-degree limit of OPM. The first 19 residues of the mature chain are not in the structure. Crystal-bound lipid and sugar molecules were ignored by the engine.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context gram_negative_om --chain A --membrane-class beta-barrel --coordinate-provenance experimental --out <output folder>
```

### membrane-04 — E. coli's milk-sugar pump (LacY)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Escherichia coli (strain note: K-12 (UniProt record); the structure file states no strain)
- **Protein:** Lactose permease (lacY); UniProt [P02920](https://www.uniprot.org/uniprotkb/P02920)
- **Structure:** PDB [1PV6](https://www.rcsb.org/structure/1PV6) — X-ray diffraction
- **Status:** ran, exit code 1
- **Why that exit code:** A placement was written. The engine exited with code 1, which it uses for helical proteins when it cannot say which face is which.
- **Result:** The engine laid a flat membrane slab about 32.0 Å thick across the protein (OPM gives 31.8 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 6.4 degrees away from OPM's. It did not decide which face is inside the cell and which is outside, and says so. For this inner-membrane setting the engine never names faces without extra position evidence, which was deliberately not supplied.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. For helical proteins this engine path is experimental; the UniProt membrane segments were an input, so the placement is not independent of UniProt for them. This path is coarse: it tries only seven membrane thicknesses (16 to 40 Å in 4 Å steps) and ten positions for the membrane's middle, so small differences in thickness or height are not meaningful. The structure is one snapshot (open toward the cell interior) of a pump that changes shape, with one engineered change (C154G), at modest resolution.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context gram_negative_im --chain A --topology-evidence <topology evidence file> --membrane-class alpha-helical --coordinate-provenance experimental --out <output folder>
```

### membrane-05 — A potassium channel from a soil bacterium (KcsA)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Streptomyces lividans (strain note: not stated in the UniProt record or structure file used)
- **Protein:** pH-gated potassium channel KcsA (kcsA); UniProt [P0A334](https://www.uniprot.org/uniprotkb/P0A334)
- **Structure:** PDB [1BL8](https://www.rcsb.org/structure/1BL8) — X-ray diffraction
- **Status:** ran, exit code 1
- **Why that exit code:** A placement was written. The engine exited with code 1, which it uses for helical proteins when it cannot say which face is which.
- **Result:** The engine laid a flat membrane slab about 28.0 Å thick across the protein (OPM gives 34.8 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 0.1 degrees away from OPM's. It did not decide which face is inside the cell and which is outside, and says so. The difference in positively charged amino acids between the two faces was below the engine's threshold. The engine has no setting for this kind of bacterium's membrane, so the animal cell-membrane setting was used as the closest two-layer model.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. For helical proteins this engine path is experimental; the UniProt membrane segments were an input, so the placement is not independent of UniProt for them. This path is coarse: it tries only seven membrane thicknesses (16 to 40 Å in 4 Å steps) and ten positions for the membrane's middle, so small differences in thickness or height are not meaningful. Only residues 23-119 of 160 per chain are in the structure, each with one engineered change (L90C). The short pore helices were not given to the engine as membrane-crossing spans.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context eukaryotic_pm --topology-evidence <topology evidence file> --membrane-class alpha-helical --coordinate-provenance experimental --out <output folder>
```

### membrane-06 — A light-powered proton pump from a salt-loving microbe (bacteriorhodopsin)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Halobacterium salinarum (strain note: NRC-1 (UniProt record); the structure file states no strain)
- **Protein:** Bacteriorhodopsin (bop); UniProt [P02945](https://www.uniprot.org/uniprotkb/P02945)
- **Structure:** PDB [1C3W](https://www.rcsb.org/structure/1C3W) — X-ray diffraction
- **Status:** ran, exit code 1
- **Why that exit code:** A placement was written. The engine exited with code 1, which it uses for helical proteins when it cannot say which face is which.
- **Result:** The engine laid a flat membrane slab about 28.0 Å thick across the protein (OPM gives 31.8 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 7.0 degrees away from OPM's. It did not decide which face is inside the cell and which is outside, and says so. The difference in positively charged amino acids between the two faces was below the engine's threshold. The engine has no setting for an archaeal membrane, so the animal cell-membrane setting was used as the closest two-layer model.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. For helical proteins this engine path is experimental; the UniProt membrane segments were an input, so the placement is not independent of UniProt for them. This path is coarse: it tries only seven membrane thicknesses (16 to 40 Å in 4 Å steps) and ten positions for the membrane's middle, so small differences in thickness or height are not meaningful. One of the three copies of the natural trimer was placed. Archaeal membrane lipids differ from the generic membrane the engine assumes.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context eukaryotic_pm --chain A --topology-evidence <topology evidence file> --membrane-class alpha-helical --coordinate-provenance experimental --out <output folder>
```

### membrane-07 — A water channel from cow red blood cells (aquaporin-1)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Bos taurus
- **Protein:** Aquaporin-1 (AQP1); UniProt [P47865](https://www.uniprot.org/uniprotkb/P47865)
- **Structure:** PDB [1J4N](https://www.rcsb.org/structure/1J4N) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** The engine laid a flat membrane slab about 28.0 Å thick across the protein (OPM gives 31.8 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 0.8 degrees away from OPM's. It also decided which face is outward; 78 of 78 amino acids lying outside the slab are on the face UniProt names. The engine chose the outward face from a rule of thumb: the cell-interior side carries more positively charged amino acids.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. For helical proteins this engine path is experimental; the UniProt membrane segments were an input, so the placement is not independent of UniProt for them. This path is coarse: it tries only seven membrane thicknesses (16 to 40 Å in 4 Å steps) and ten positions for the membrane's middle, so small differences in thickness or height are not meaningful. One of the four copies of the natural channel was placed. UniProt marks the span boundaries as inferred from a related protein (by similarity), and those spans were an input.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context eukaryotic_pm --chain A --topology-evidence <topology evidence file> --membrane-class alpha-helical --coordinate-provenance experimental --out <output folder>
```

### membrane-08 — The dim-light sensor in cow eyes (rhodopsin, a G protein-coupled receptor)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Bos taurus
- **Protein:** Rhodopsin (RHO); UniProt [P02699](https://www.uniprot.org/uniprotkb/P02699)
- **Structure:** PDB [1U19](https://www.rcsb.org/structure/1U19) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** The engine laid a flat membrane slab about 28.0 Å thick across the protein (OPM gives 31.2 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 12.4 degrees away from OPM's. It also decided which face is outward; 186 of 186 amino acids lying outside the slab are on the face UniProt names. The engine chose the outward face from a rule of thumb: the cell-interior side carries more positively charged amino acids.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. For helical proteins this engine path is experimental; the UniProt membrane segments were an input, so the placement is not independent of UniProt for them. This path is coarse: it tries only seven membrane thicknesses (16 to 40 Å in 4 Å steps) and ten positions for the membrane's middle, so small differences in thickness or height are not meaningful. Chain A only (the file holds a second copy, which was not used). In the eye this protein sits in internal disc membranes, not only the outer cell membrane the engine's setting names.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context eukaryotic_pm --chain A --topology-evidence <topology evidence file> --membrane-class alpha-helical --coordinate-provenance experimental --out <output folder>
```

### membrane-09 — A two-helix pair from human red blood cells (glycophorin A)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Homo sapiens
- **Protein:** Glycophorin-A (membrane-crossing segment) (GYPA); UniProt [P02724](https://www.uniprot.org/uniprotkb/P02724)
- **Structure:** PDB [1AFO](https://www.rcsb.org/structure/1AFO) — Solution NMR
- **Status:** ran, exit code 0
- **Result:** The engine laid a flat membrane slab about 28.0 Å thick across the protein (OPM gives 31.9 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 5.1 degrees away from OPM's. It also decided which face is outward; 21 of 21 amino acids lying outside the slab are on the face UniProt names. The engine chose the outward face from a rule of thumb: the cell-interior side carries more positively charged amino acids.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. For helical proteins this engine path is experimental; the UniProt membrane segments were an input, so the placement is not independent of UniProt for them. This path is coarse: it tries only seven membrane thicknesses (16 to 40 Å in 4 Å steps) and ten positions for the membrane's middle, so small differences in thickness or height are not meaningful. A 40-residue fragment measured in detergent droplets by NMR, not in a membrane; only the first of 20 deposited NMR models was used.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context tm_receptor --topology-evidence <topology evidence file> --membrane-class alpha-helical --coordinate-provenance experimental --out <output folder>
```

### membrane-10 — A pH-controlled calcium leak channel from Bacillus subtilis (YetJ / CalJ)

- **Engine:** Membrane Orientor (memorient), version 0.3.0
- **Organism:** Bacillus subtilis (strain: 168)
- **Protein:** pH-sensitive calcium channel (YetJ, now CalJ) (calJ); UniProt [O31539](https://www.uniprot.org/uniprotkb/O31539)
- **Structure:** PDB [4PGR](https://www.rcsb.org/structure/4PGR) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** The engine laid a flat membrane slab about 32.0 Å thick across the protein (OPM gives 29.8 Å; 1 Å is a ten-billionth of a metre). The direction through that membrane is 15.7 degrees away from OPM's. It also decided which face is outward; 43 of 43 amino acids lying outside the slab are on the face UniProt names. The engine chose the outward face from a rule of thumb: the cell-interior side carries more positively charged amino acids. The engine has no setting for this kind of bacterium's membrane, so the animal cell-membrane setting was used as the closest two-layer model.
- **Limits:** The slab is a geometric model, not an observed membrane: it does not show lipids, and does not prove which parts are exposed on a living cell or reachable by antibodies or drugs. OPM is itself a computed reference, not a direct experiment, so closeness to it is agreement between two calculations. For helical proteins this engine path is experimental; the UniProt membrane segments were an input, so the placement is not independent of UniProt for them. This path is coarse: it tries only seven membrane thicknesses (16 to 40 Å in 4 Å steps) and ten positions for the membrane's middle, so small differences in thickness or height are not meaningful. One crystal conformation of a channel that opens and closes.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
memorient run --structure <downloaded structure file> --context eukaryotic_pm --chain A --topology-evidence <topology evidence file> --membrane-class alpha-helical --coordinate-provenance experimental --out <output folder>
```

## Conformational resemblance (StateAtlas 0.2.0): 10 examples

10 ran and 0 failed.

### state-01 — Adenylate kinase: open versus clamped shut on its substrates

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Escherichia coli (strain: K-12 (UniProt reference entry))
- **Protein:** Adenylate kinase (adk); UniProt [P69441](https://www.uniprot.org/uniprotkb/P69441)
- **Structure:** PDB [4AKE](https://www.rcsb.org/structure/4AKE) — X-ray diffraction
- **Structure:** PDB [1AKE](https://www.rcsb.org/structure/1AKE) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 214 residues could be matched between the shapes. The second copy of the closed enzyme lies 0.35 A from the closed reference and 7.14 A from the open one, so the engine calls it closed-like (its 'active_like' slot) with a very wide margin. The two shapes differ by several angstroms over the whole chain, in line with the 'two very different conformations' the 1996 paper describes.
- **Limits:** One number for the whole chain: it does not say which parts move (lid, AMP-binding arm) or by how much each. Both copies come from one crystal, so they share packing; this is not an independent experiment. Resemblance is not enzyme activity.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain B --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-02 — Maltose-binding protein: open clam versus closed on maltose

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Escherichia coli (strain: K-12 (UniProt reference entry))
- **Protein:** Maltose/maltodextrin-binding periplasmic protein (MBP) (malE); UniProt [P0AEX9](https://www.uniprot.org/uniprotkb/P0AEX9)
- **Structure:** PDB [1OMP](https://www.rcsb.org/structure/1OMP) — X-ray diffraction
- **Structure:** PDB [1ANF](https://www.rcsb.org/structure/1ANF) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 370 residues in the crystal structures were matched. The query is the maltose-bound structure itself, so its distance to the closed reference is 0 by construction (a control); the informative number is its 3.77 A distance from the open form. The engine therefore calls it closed-like, which is guaranteed here and is not an independent test.
- **Limits:** Self-check: the query is one of the two references, so the call itself proves nothing; only the between-shape distance is informative. A single whole-protein RMSD understates a rigid hinge motion and does not give the 35 degree angle. 26 of the 396 UniProt residues have no coordinates in either crystal (likely the export signal peptide; not checked here).

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain A --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-03 — Calmodulin: calcium-free versus calcium-loaded

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Homo sapiens (calcium-bound crystal) and Xenopus laevis (calcium-free NMR)
- **Protein:** Calmodulin-1 (CALM1); UniProt [P0DP23](https://www.uniprot.org/uniprotkb/P0DP23)
- **Structure:** PDB [1CFD](https://www.rcsb.org/structure/1CFD) — Solution nmr
- **Structure:** PDB [1CLL](https://www.rcsb.org/structure/1CLL) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** 144 residues were matched (the calcium-free NMR model has 148; four end residues have no partner in the crystal). The calcium-bound query is itself a reference, so its distance to that reference is 0 by construction; it lies 10.83 A from the calcium-free shape, the largest change in this set. Most of that number comes from the two halves sitting in different relative positions, not only from changes inside each half.
- **Limits:** Self-check, so the call itself is guaranteed. One whole-molecule RMSD mixes the inter-lobe swing with the local opening of each lobe; comparing each lobe separately would be needed to see the calcium-driven change itself. The central helix in crystals may be shaped by packing (the paper discusses crystal packing). NMR and X-ray coordinates have different kinds of uncertainty.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain A --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-04 — Haemoglobin alpha chain: T (deoxy) versus R (oxy)

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Homo sapiens
- **Protein:** Hemoglobin subunit alpha (HBA1; HBA2); UniProt [P69905](https://www.uniprot.org/uniprotkb/P69905)
- **Structure:** PDB [2HHB](https://www.rcsb.org/structure/2HHB) — X-ray diffraction
- **Structure:** PDB [1HHO](https://www.rcsb.org/structure/1HHO) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 141 alpha-chain residues were matched. The second alpha chain of the deoxy crystal (chain C) lies 0.23 A from the deoxy reference and 0.66 A from the oxy one, so the engine calls it T-like (its 'inactive_like' slot) with a 0.43 A margin, just above the declared 0.25 A minimum. The shapes of a single alpha chain in T and R differ by well under 1 A.
- **Limits:** Compares one alpha chain only. The main T-to-R change is quaternary (how the four chains sit together), which a single-chain comparison cannot see; the engine compares one chain at a time. The margin depends on the borrowed 0.25 A threshold. 1HHO stores half the tetramer; the full molecule is built by crystal symmetry.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain C --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-05 — Ribose-binding protein: open forms versus closed on ribose

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Ribose import binding protein RbsB (rbsB); UniProt [P02925](https://www.uniprot.org/uniprotkb/P02925)
- **Structure:** PDB [1URP](https://www.rcsb.org/structure/1URP) — X-ray diffraction
- **Structure:** PDB [2DRI](https://www.rcsb.org/structure/2DRI) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 271 residues present in the crystals were matched. Chain B of the open crystal lies 0.14 A from chain A and 4.13 A from the ribose-bound closed form, so the engine calls it open-like (its 'inactive_like' slot) with a margin of about 4 A.
- **Limits:** Which of the 43/50/64 degree forms corresponds to which chain of 1URP was not checked in this session, so the near-identity of chains A and B is a computed fact without a paper match. Whole-protein RMSD does not report the hinge angle. Only chains A and B were used; chains C and D were not compared.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain B --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-06 — DHFR: Met20 loop closed versus occluded

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Escherichia coli (strain: K-12 (UniProt reference entry))
- **Protein:** Dihydrofolate reductase (folA); UniProt [P0ABQ4](https://www.uniprot.org/uniprotkb/P0ABQ4)
- **Structure:** PDB [1RX4](https://www.rcsb.org/structure/1RX4) — X-ray diffraction
- **Structure:** PDB [1RX2](https://www.rcsb.org/structure/1RX2) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 159 residues were matched. The closed-loop structure is itself a reference, so its distance to that reference is 0 by construction; it lies 1.25 A from the occluded-loop shape. That small whole-protein number reflects a change concentrated in one loop and some subdomain shifts. The occluded file has 39 of 48 cofactor atoms, with the nicotinamide ring absent, versus 48 of 48 in the closed file (counted from the downloaded files).
- **Limits:** Self-check, so the call is guaranteed. The per-entry assignment of 1RX2 as closed and 1RX4 as occluded rests on the paper's rule plus the absent nicotinamide atoms, not on a table read in this session. A whole-protein RMSD dilutes a one-loop change; it does not localise it.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain A --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-07 — LAO-binding protein: open versus closed on lysine

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Salmonella enterica serovar Typhimurium (strain: LT2 (UniProt reference entry))
- **Protein:** Lysine/arginine/ornithine-binding periplasmic protein (LAO) (argT); UniProt [P02911](https://www.uniprot.org/uniprotkb/P02911)
- **Structure:** PDB [2LAO](https://www.rcsb.org/structure/2LAO) — X-ray diffraction
- **Structure:** PDB [1LST](https://www.rcsb.org/structure/1LST) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 238 residues in the crystals were matched. The lysine-bound query is itself a reference (distance 0 by construction); it lies 4.70 A from the open form. The engine calls it closed-like, which is guaranteed for a self-check; the between-shape distance is the informative number.
- **Limits:** Self-check. RMSD does not report the hinge torsion. 22 of the 260 UniProt residues have no coordinates in either crystal (likely the export signal peptide; not checked here).

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain A --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-08 — H-Ras: GDP (off) versus GTP-analogue (on)

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Homo sapiens
- **Protein:** GTPase HRas (HRAS); UniProt [P01112](https://www.uniprot.org/uniprotkb/P01112)
- **Structure:** PDB [4Q21](https://www.rcsb.org/structure/4Q21) — X-ray diffraction
- **Structure:** PDB [5P21](https://www.rcsb.org/structure/5P21) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** 166 residues were matched (the GDP structure has 168; two have no partner). The GTP-analogue structure is itself a reference (distance 0 by construction) and lies 1.64 A from the GDP shape. The engine calls it 'active_like', guaranteed for a self-check.
- **Limits:** Self-check. One RMSD cannot say that the change lives in switch I and II; per-residue comparison would. The two structures come from different laboratories. Resemblance to the GTP-bound shape is not proof of signalling activity.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain A --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-09 — Glutamine-binding protein: open copies versus closed on glutamine

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Escherichia coli (strain: K-12 (UniProt reference entry))
- **Protein:** Glutamine-binding periplasmic protein (GlnBP) (glnH); UniProt [P0AEQ3](https://www.uniprot.org/uniprotkb/P0AEQ3)
- **Structure:** PDB [1GGG](https://www.rcsb.org/structure/1GGG) — X-ray diffraction
- **Structure:** PDB [1WDN](https://www.rcsb.org/structure/1WDN) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** 220 residues were matched (the closed structure has 223; three have no partner). Chain B of the open crystal lies 0.58 A from chain A and 5.33 A from the glutamine-bound form, so the engine calls it open-like (its 'inactive_like' slot) with a 4.75 A margin.
- **Limits:** Both open copies come from one crystal and share packing. RMSD does not report hinge angles. 25 to 28 of the 248 UniProt residues have no coordinates in these crystals (not checked which).

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain B --reference-set <reference-set file> --out <output folder> --prototype-scope
```

### state-10 — CheY: resting versus activated (phosphoryl mimic)

- **Engine:** StateAtlas, version 0.2.0
- **Organism:** Escherichia coli (strain: K-12 (UniProt reference entry))
- **Protein:** Chemotaxis protein CheY (cheY); UniProt [P0AE67](https://www.uniprot.org/uniprotkb/P0AE67)
- **Structure:** PDB [3CHY](https://www.rcsb.org/structure/3CHY) — X-ray diffraction
- **Structure:** PDB [1FQW](https://www.rcsb.org/structure/1FQW) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 128 residues were matched. Chain B of the activated crystal lies 0.16 A from chain A and 0.84 A from the resting structure, so the engine calls it activated-like (its 'active_like' slot) with a 0.68 A margin. The whole-protein difference between resting and activated CheY is under 1 A.
- **Limits:** The two copies share one crystal. The change is local (loops, Thr87/Tyr106) and a whole-protein RMSD does not show where. The resting crystal contains sulfate ions; the activated one has manganese in the magnesium site (Lee et al. 2001). Resemblance is not signalling activity.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
state-atlas run --manifest <manifest file> --structure <downloaded structure file> --chain B --reference-set <reference-set file> --out <output folder> --prototype-scope
```

## Functional-site context (SiteContext 0.1.0): 10 examples

10 ran and 0 failed.

### functional-01 — Hen egg-white lysozyme: the two acids that cut bacterial cell walls

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Gallus gallus (chicken) - not a microbe
- **Protein:** Lysozyme C (LYZ); UniProt [P00698](https://www.uniprot.org/uniprotkb/P00698)
- **Structure:** PDB [1HEW](https://www.rcsb.org/structure/1HEW) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 7 annotated positions landed on the expected residues: UniProt 53 and 70 are Glu35 and Asp52 in the structure's own numbering. The bound tri-sugar (NAG) sits 4.03 A from Asp52 and 5.95 A from Glu35, but 2.40 A from Asp101, a substrate-binding residue. This fits the paper, which places this inhibitor in subsites A to C, next to the catalytic site rather than across it. fpocket found 8 pockets; the highest-ranked one lined by a labelled residue is pocket 1 (score 0.6267), which includes E35, D52, N59. 4 of the 7 labelled residues line at least one pocket.
- **Limits:** The sugar is an inhibitor bound at about 55% occupancy (paper), not a substrate being cut. Distances do not show catalysis. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-01 --out <output folder>
fpocket -f <structure file>
# convert the structure file to PDB format for fpocket (a small helper that is not part of the public packages)
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-02 — TEM-1 beta-lactamase: the serine that destroys penicillin

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Escherichia coli (strain note: not stated in the PDB entry (the bla gene is plasmid-borne))
- **Protein:** Beta-lactamase TEM (bla); UniProt [P62593](https://www.uniprot.org/uniprotkb/P62593)
- **Structure:** PDB [1BTL](https://www.rcsb.org/structure/1BTL) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 6 M-CSA catalytic residues mapped and matched: UniProt 68 is Ser70 in the structure. There is no antibiotic in this crystal; the only bound group is one sulfate ion, 3.36 A from Ser70 and 2.90 A from Ser130, sitting in the substrate-binding site, as the paper describes. fpocket found 9 pockets, but none is lined by a labelled residue.
- **Limits:** No substrate or inhibitor is present, so this structure supports the site's location, not how it binds a drug. Two residues in the chain differ from the UniProt reference (identity 0.992). fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-02 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-03 — E. coli dihydrofolate reductase: where folate and NADP+ sit

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Escherichia coli (strain note: K-12 (UniProt reference entry; the PDB entry lists the species only))
- **Protein:** Dihydrofolate reductase (folA); UniProt [P0ABQ4](https://www.uniprot.org/uniprotkb/P0ABQ4)
- **Structure:** PDB [1RX2](https://www.rcsb.org/structure/1RX2) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 11 UniProt binding positions mapped. Each one's closest bound molecule is the one UniProt says it binds: Asp27 is 2.62 A from folate, Ala7 is 2.80 A from NADP+, the five substrate positions all have folate as their nearest neighbour, and the six NADP+ positions all have NADP+. Both declared molecules are present at the site. fpocket found 4 pockets; the highest-ranked one lined by a labelled residue is pocket 1 (score 1.3335), which includes I5, A7, D27, H45, T46, S63, S64, K76. 9 of the 11 labelled residues line at least one pocket.
- **Limits:** The folate here is a stand-in for the real substrate (dihydrofolate). Being close does not measure how tightly they bind. Several UniProt NADP+ ranges (13-19, 95-102) were not included. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-03 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-04 — Human carbonic anhydrase II: the zinc and its three histidines

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Homo sapiens (human) - not a microbe
- **Protein:** Carbonic anhydrase 2 (CA2); UniProt [P00918](https://www.uniprot.org/uniprotkb/P00918)
- **Structure:** PDB [3KS3](https://www.rcsb.org/structure/3KS3) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 6 M-CSA residues mapped and matched. The zinc sits 2.03, 2.04 and 2.02 A from His94, His96 and His119, the distance of a direct bond. His64 is 7.56 A away, as expected for a residue that relays protons from a distance. UniProt Thr198 maps to Thr199, because the structure uses the traditional carbonic-anhydrase numbering, which is offset by one there. fpocket found 13 pockets; the highest-ranked one lined by a labelled residue is pocket 2 (score 0.3142), which includes H64. 6 of the 6 labelled residues line at least one pocket.
- **Limits:** Distances fit direct metal binding but this run does not measure bond chemistry or activity. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-04 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-05 — Bovine trypsin: the catalytic triad and the specificity pocket

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Bos taurus (cattle) - not a microbe
- **Protein:** Serine protease 1 (cationic trypsin) (PRSS1); UniProt [P00760](https://www.uniprot.org/uniprotkb/P00760)
- **Structure:** PDB [3PTB](https://www.rcsb.org/structure/3PTB) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 11 UniProt positions mapped despite the two numbering systems: UniProt 63, 107 and 200 are His57, Asp102 and Ser195 in the structure. The benzamidine inhibitor sits 2.87 A from Asp189, the pocket floor that picks lysine and arginine, and 3.65 A from Ser195. The calcium sits 2.28 to 2.40 A from the four calcium-site residues. fpocket found 10 pockets; the highest-ranked one lined by a labelled residue is pocket 1 (score 0.5582), which includes D189, S190, Q192, S195. 6 of the 11 labelled residues line at least one pocket.
- **Limits:** Benzamidine is a small inhibitor, not a protein substrate. Some calcium-site residues (for example Val75) can only bind through their backbone, so the residue-letter check there only confirms the sequence. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-05 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-06 — HIV-1 protease: one catalytic aspartate from each half

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Human immunodeficiency virus 1 (strain note: UniProt reference isolate HXB2; the PDB entry lists HIV-1 (taxid 11676))
- **Protein:** HIV-1 protease (part of the Gag-Pol polyprotein) (gag-pol); UniProt [P04585](https://www.uniprot.org/uniprotkb/P04585)
- **Structure:** PDB [1HVR](https://www.rcsb.org/structure/1HVR) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 3 M-CSA positions mapped onto chain A: UniProt 513 is Asp25. The cyclic urea inhibitor sits 2.86 A from Asp25, right in the catalytic site. The 98 mapped residues cover only 6.8% of the polyprotein, which is expected because the protease is one small piece of it. fpocket found 6 pockets; the highest-ranked one lined by a labelled residue is pocket 1 (score 1.071), which includes D25, G27. 2 of the 3 labelled residues line at least one pocket.
- **Limits:** Only chain A was mapped, so the partner chain's Asp25 (which shares the site) is not checked in this run. Residue 67 is an oxidised cysteine (CSO) that StructQC leaves out of the map (a known limit). fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-06 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-07 — Subtilisin E: a catalytic serine deliberately removed

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Bacillus subtilis (strain note: 168 (UniProt reference entry; the PDB entry lists the species only))
- **Protein:** Subtilisin E (aprE); UniProt [P04189](https://www.uniprot.org/uniprotkb/P04189)
- **Structure:** PDB [1SCJ](https://www.rcsb.org/structure/1SCJ) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** 12 of 13 positions matched. Position 327, the catalytic serine (Ser221), was flagged role_mismatch: the structure carries cysteine there. This is correct, since the paper describes this crystal as the Ser221Cys mutant. The two calcium ions sit 2.47 to 3.38 A from the 10 UniProt calcium-site residues. fpocket found 17 pockets; the highest-ranked one lined by a labelled residue is pocket 2 (score 0.1982), which includes H64, C221. 5 of the 13 labelled residues line at least one pocket.
- **Limits:** The mismatch says only that the residue differs. It cannot tell whether the cysteine still works, though the paper reports it still cut its pro-peptide (60-80%). Most calcium-site residues bind by their backbone, so their letter check only confirms the sequence. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-07 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-08 — Human acetylcholinesterase bound to the Alzheimer's drug donepezil

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Homo sapiens (human) - not a microbe
- **Protein:** Acetylcholinesterase (ACHE); UniProt [P22303](https://www.uniprot.org/uniprotkb/P22303)
- **Structure:** PDB [4EY7](https://www.rcsb.org/structure/4EY7) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 3 triad positions mapped to chain A and matched. Donepezil sits 3.89 A from Ser203 and 3.66 A from His447, so the drug reaches the catalytic site. Glu334 is 7.60 A away, deeper in the triad. fpocket found 58 pockets; the highest-ranked one lined by a labelled residue is pocket 2 (score 0.8757), which includes S203, H447. 2 of the 3 labelled residues line at least one pocket.
- **Limits:** Only chain A was mapped (the crystal holds two chains). Closeness to the triad does not measure how strongly donepezil blocks the enzyme. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-08 --out <output folder>
fpocket -f <structure file>
# convert the structure file to PDB format for fpocket (a small helper that is not part of the public packages)
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-09 — E. coli alkaline phosphatase: two zincs, one magnesium and a phosphate

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Escherichia coli (strain note: K-12 (UniProt reference entry; the PDB entry lists the species only))
- **Protein:** Alkaline phosphatase (phoA); UniProt [P00634](https://www.uniprot.org/uniprotkb/P00634)
- **Structure:** PDB [1ALK](https://www.rcsb.org/structure/1ALK) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 12 positions mapped onto chain A and matched. Ser102 is 1.92 A from the phosphate, and 8 of the 10 metal-ligand residues sit 1.80 to 2.20 A from a zinc or the magnesium (Asp153 is 4.02 A from magnesium; Lys328's nearest group is the phosphate at 4.89 A). Zinc, magnesium and phosphate were all found at the site. fpocket found 33 pockets; the highest-ranked one lined by a labelled residue is pocket 10 (score 0.1655), which includes H331. 5 of the 12 labelled residues line at least one pocket.
- **Limits:** Only chain A of the two-chain enzyme was mapped. A 1.92 A serine-phosphate distance is very close, but this run cannot tell whether the phosphate is bonded to the serine. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain A --subject-id functional-09 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

### functional-10 — Thermolysin: a heat-stable zinc protease with a bound dipeptide

- **Engine:** SiteContext (after StructQC residue mapping and fpocket pocket detection), version site-context 0.1.0; structqc 0.1.0; fpocket 4.2.3
- **Organism:** Bacillus thermoproteolyticus (strain: not stated (natural source))
- **Protein:** Thermolysin (npr); UniProt [P00800](https://www.uniprot.org/uniprotkb/P00800)
- **Structure:** PDB [8TLN](https://www.rcsb.org/structure/8TLN) — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** All 7 M-CSA positions mapped onto chain E and matched. The zinc sits 1.93, 1.97 and 1.88 A from His142, His146 and Glu166, and Glu143 is 2.98 A from the bound valine. The engine marked calcium 'elsewhere in file' (nearest 9.48 A): it is present, but only structural calcium sites lie away from the catalytic residues annotated here. fpocket found 9 pockets; the highest-ranked one lined by a labelled residue is pocket 1 (score 0.264), which includes E143, H146, Y157, D226, H231. 5 of the 7 labelled residues line at least one pocket.
- **Limits:** The calcium warning reflects which residues were annotated, not a problem with the structure. The dipeptide is a product-like ligand, not proof of a reaction. fpocket (4.2.3, default settings) ran on the whole deposited file and treats bound ligands, metals and other chains as part of the protein, so a cavity already filled by a ligand can be missed, split or ranked low. Its score ranks cavity shape; it does not measure function, binding or druggability, and pockets are not compared across proteins.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --reference-fasta <UniProt FASTA file> --provenance <provenance file> --chain E --subject-id functional-10 --out <output folder>
fpocket -f <structure file>
# convert fpocket's output folder to a JSON file for site-context (a small helper that is not part of the public packages)
site-context run --manifest <manifest file> --structure <downloaded structure file> --annotations <annotation file> --pocket-result <fpocket result JSON> --out <output folder>
```

## Biological assembly and interfaces (AssemblyContext 0.1.0): 10 examples

10 ran and 0 failed.

### assembly-01 — Haemoglobin: how one alpha chain touches its three partners

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0; structqc 0.1.0
- **Organism:** Homo sapiens (human)
- **Protein:** Haemoglobin subunit alpha (chain A), with beta chains B and D and alpha chain C (HBA1); UniProt [P69905](https://www.uniprot.org/uniprotkb/P69905)
- **Structure:** PDB [4HHB](https://www.rcsb.org/structure/4HHB), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Chain A has 41 residues within 5 Å of another chain, touching 3 partners; most contacts go to beta chain B (22 residues). Packing into the assembly hides about 22% of its surface (1760 Å²). All 4 chains the PDB assembly declares were present.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. Haem groups, phosphate and water were left out on purpose (polymer-only), so haem-to-protein contacts are not counted here.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain A --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P69905 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain A --relationship exact_protein --reference-id 'PDB:4HHB assembly 1' --expected-chains A,B,C,D --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-02 — Barnase and barstar: a toxin and its built-in antidote

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0; structqc 0.1.0
- **Organism:** Bacillus amyloliquefaciens (strain: not stated in the PDB entry)
- **Protein:** Barnase (chain A), with its inhibitor barstar (chain D); UniProt [P00648](https://www.uniprot.org/uniprotkb/P00648)
- **Structure:** PDB [1BRS](https://www.rcsb.org/structure/1BRS), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Chain A has 22 residues within 5 Å of another chain, touching 1 partner; most contacts go to barstar (chain D) (22 residues). Packing into the assembly hides about 13% of its surface (787 Å²). All 2 chains the PDB assembly declares were present. His102, named in the sources, is among the contact residues.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. The paper used a barstar double mutant (Cys40Ala, Cys82Ala); the crystal holds three barnase–barstar pairs and only assembly 1 (A with D) was used. Water, which the paper says fills gaps at this interface, was left out.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain A --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P00648 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain A --relationship exact_protein --reference-id 'PDB:1BRS assembly 1' --expected-chains A,D --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-03 — Trypsin and BPTI: an inhibitor plugged into a protease

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0; structqc 0.1.0
- **Organism:** Bos taurus (cattle)
- **Protein:** Bovine pancreatic trypsin inhibitor, BPTI (chain I), with beta-trypsin (chain E); UniProt [P00974](https://www.uniprot.org/uniprotkb/P00974)
- **Structure:** PDB [2PTC](https://www.rcsb.org/structure/2PTC), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Chain I has 14 residues within 5 Å of another chain, touching 1 partner; most contacts go to trypsin (chain E) (14 residues). Packing into the assembly hides about 20% of its surface (777 Å²). All 2 chains the PDB assembly declares were present. Lys15, named in the sources, is among the contact residues.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. The primary paper is cited from the PDB entry's own record; a PubMed lookup for it returned an unrelated article, so no DOI is given.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain I --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P00974 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain I --relationship exact_protein --reference-id 'PDB:2PTC assembly 1' --expected-chains E,I --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-04 — TEM-1 beta-lactamase gripped by the inhibitor protein BLIP

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0; structqc 0.1.0
- **Organism:** Escherichia coli (strain: not stated in the PDB entry)
- **Protein:** TEM-1 beta-lactamase (chain A), with BLIP from Streptomyces clavuligerus (chain B) (bla); UniProt [P62593](https://www.uniprot.org/uniprotkb/P62593)
- **Structure:** PDB [1JTG](https://www.rcsb.org/structure/1JTG), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Chain A has 35 residues within 5 Å of another chain, touching 1 partner; most contacts go to BLIP (chain B) (35 residues). Packing into the assembly hides about 12% of its surface (1332 Å²). All 2 chains the PDB assembly declares were present. The engine warns that 1 gap(s) in the chain sit next to the interface, so contacts there are a lower bound.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. The PDB entry's primary paper describes a different inhibitor (BLIP-II); the TEM-1–BLIP structure paper is the entry's related citation. The crystal holds two TEM-1–BLIP pairs; only assembly 1 (A with B) was used.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain A --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P62593 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain A --relationship exact_protein --reference-id 'PDB:1JTG assembly 1' --expected-chains A,B --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-05 — An antibody (HyHEL-10 Fab) bound to hen egg-white lysozyme

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0; structqc 0.1.0
- **Organism:** Gallus gallus (chicken); antibody from Mus musculus (mouse)
- **Protein:** Hen egg-white lysozyme (chain Y), with HyHEL-10 Fab light chain L and heavy chain H (LYZ); UniProt [P00698](https://www.uniprot.org/uniprotkb/P00698)
- **Structure:** PDB [3HFM](https://www.rcsb.org/structure/3HFM), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Chain Y has 22 residues within 5 Å of another chain, touching 2 partners; most contacts go to antibody heavy chain H (13 residues). Packing into the assembly hides about 13% of its surface (838 Å²). All 3 chains the PDB assembly declares were present. The contact residues fall into 4 separate stretches of the lysozyme sequence (Trp63 among them), so the footprint is discontinuous, as the paper reports.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. A 5 Å contact rule is not the paper's epitope definition, so stretch counts need not match exactly. Resolution is 3.0 Å.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain Y --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P00698 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain Y --relationship exact_protein --reference-id 'PDB:3HFM assembly 1' --expected-chains L,H,Y --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-06 — E. coli trp repressor gripping its operator DNA

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0; structqc 0.1.0
- **Organism:** Escherichia coli (strain note: K-12 (PDB entry: K12 substr.; UniProt: strain K12))
- **Protein:** Trp repressor (chain A), with its partner subunit (chain C) and two DNA strands (chains I and J) (trpR); UniProt [P0A881](https://www.uniprot.org/uniprotkb/P0A881)
- **Structure:** PDB [1TRO](https://www.rcsb.org/structure/1TRO), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Chain A has 69 residues within 5 Å of another chain, touching 3 partners; most contacts go to the other repressor subunit (chain C) (53 residues). Packing into the assembly hides about 39% of its surface (3244 Å²). All 4 chains the PDB assembly declares were present. The engine warns that 2 gap(s) in the chain sit next to the interface, so contacts there are a lower bound.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. Contacts are counted per residue, so this run cannot say whether a contact is to the DNA backbone or to a base. The bound tryptophan was left out (polymer-only). The crystal holds two copies; only assembly 1 was used.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain A --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P0A881 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain A --relationship exact_protein --reference-id 'PDB:1TRO assembly 1' --expected-chains I,J,A,C --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-07 — Insulin hexamer: six insulin molecules packed around zinc

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0 with the 2026-12-01 FreeSASA fix; structqc 0.1.0
- **Organism:** Sus scrofa (pig)
- **Protein:** Insulin B chain (chain B), in the 12-chain hexamer (6 A chains, 6 B chains) (INS); UniProt [P01315](https://www.uniprot.org/uniprotkb/P01315)
- **Structure:** PDB [4INS](https://www.rcsb.org/structure/4INS), assembly 3 — X-ray diffraction
- **Status:** ran, exit code 0
- **Earlier attempt:** failed (exit code 2): Multi-letter chain names (A-2 ...) made the engine hand FreeSASA an mmCIF file that FreeSASA 2.1.3 could not read. The failed attempt is kept on the card; this example was run again on the corrected engine.
- **Result:** Chain B has 29 residues within 5 Å of another chain, touching 7 partners; most contacts go to insulin A chain A (20 residues). Packing into the assembly hides about 64% of its surface (2151 Å²). All 12 chains the PDB assembly declares were present. The first attempt on 2026-12-01 failed on an engine bug (FreeSASA could not read multi-letter chain names such as A-2), fixed the same day; this is the rerun with the identical command on the fixed engine. Its contacts are identical to the earlier diagnostic rerun.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. Assembly 3 is software-defined (computed by the PDB), not stated by the authors. Zinc was left out (polymer-only).

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain B --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P01315 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain B --relationship exact_protein --reference-id 'PDB:4INS assembly 3' --expected-chains A,B,C,D,A-2,B-2,C-2,D-2,A-3,B-3,C-3,D-3 --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-08 — Streptavidin tetramer with biotin

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0 with the 2026-12-01 FreeSASA fix; structqc 0.1.0
- **Organism:** Streptomyces avidinii (strain: not stated in the PDB entry)
- **Protein:** Streptavidin (chain A), with its three symmetry copies (A-2, A-3, A-4); UniProt [P22629](https://www.uniprot.org/uniprotkb/P22629)
- **Structure:** PDB [1STP](https://www.rcsb.org/structure/1STP), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Earlier attempt:** failed (exit code 2): Multi-letter chain names (A-2 ...) made the engine hand FreeSASA an mmCIF file that FreeSASA 2.1.3 could not read. The failed attempt is kept on the card; this example was run again on the corrected engine.
- **Result:** Chain A has 58 residues within 5 Å of another chain, touching 3 partners; most contacts go to streptavidin copy A-4 (48 residues). Packing into the assembly hides about 31% of its surface (2218 Å²). All 4 chains the PDB assembly declares were present. The first attempt on 2026-12-01 failed on an engine bug (FreeSASA could not read multi-letter chain names such as A-2), fixed the same day; this is the rerun with the identical command on the fixed engine. Its contacts are identical to the earlier diagnostic rerun.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. Biotin was left out (polymer-only), so biotin contacts are not counted. The tetramer is built from one chain by symmetry.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain A --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P22629 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain A --relationship exact_protein --reference-id 'PDB:1STP assembly 1' --expected-chains A,A-2,A-3,A-4 --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-09 — Chaperonin-10 (GroES family) heptamer of Mycobacterium leprae

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0; structqc 0.1.0
- **Organism:** Mycobacterium leprae (strain: TN (UniProt))
- **Protein:** Chaperonin-10 / co-chaperonin GroES (chain A), in a ring of seven identical chains A–G (groES); UniProt [P24301](https://www.uniprot.org/uniprotkb/P24301)
- **Structure:** PDB [1LEP](https://www.rcsb.org/structure/1LEP), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Result:** Chain A has 7 residues within 5 Å of another chain, touching 2 partners; most contacts go to ring neighbour G (4 residues). Packing into the assembly hides about 4% of its surface (213 Å²). All 7 chains the PDB assembly declares were present. This model has only one atom per residue, so these contact and surface numbers are far smaller than a full-atom model would give.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. Every residue in this file is a single Cα atom (567 of 567 atoms), so a 5 Å all-atom contact rule badly undercounts contacts and the surface areas are not meaningful. The engine ran without warning about this. The flexible loop that binds GroEL is not resolved.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain A --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P24301 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain A --relationship exact_protein --reference-id 'PDB:1LEP assembly 1' --expected-chains A,B,C,D,E,F,G --atom-scope polymer_only --report-unresolved --out <output folder>
```

### assembly-10 — E. coli aspartate transcarbamoylase: 12 chains, two kinds

- **Engine:** AssemblyContext (after StructQC, which it requires), version assembly-context 0.1.0 with the 2026-12-01 FreeSASA fix; structqc 0.1.0
- **Organism:** Escherichia coli (strain: K-12 (UniProt))
- **Protein:** Aspartate transcarbamoylase catalytic chain (chain A), in the 12-chain enzyme (6 catalytic, 6 regulatory) (pyrB); UniProt [P0A786](https://www.uniprot.org/uniprotkb/P0A786)
- **Structure:** PDB [1D09](https://www.rcsb.org/structure/1D09), assembly 1 — X-ray diffraction
- **Status:** ran, exit code 0
- **Earlier attempt:** failed (exit code 2): Multi-letter chain names (A-2 ...) made the engine hand FreeSASA an mmCIF file that FreeSASA 2.1.3 could not read. The failed attempt is kept on the card; this example was run again on the corrected engine.
- **Result:** Chain A has 84 residues within 5 Å of another chain, touching 5 partners; most contacts go to catalytic chain A-2 (28 residues). Packing into the assembly hides about 24% of its surface (3072 Å²). All 12 chains the PDB assembly declares were present. The first attempt on 2026-12-01 failed on an engine bug (FreeSASA could not read multi-letter chain names such as A-2), fixed the same day; this is the rerun with the identical command on the fixed engine. Its contacts are identical to the earlier diagnostic rerun.
- **Limits:** Touching within 5 Å in one crystal structure does not prove the contact is strong, that it holds in solution, or that it matters for function; buried surface is geometry from one coordinate state, not binding energy. Crystal-packing contacts outside the declared assembly are not examined. PALA and zinc were left out (polymer-only). The DOI recorded for this paper is in an old long format, so the PubMed link is given instead.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
structqc run --structure <downloaded structure file> --chain A --reference-fasta <UniProt FASTA file> --provenance <provenance file> --subject-id UniProt:P0A786 --out <output folder>
assembly-context run --manifest <manifest file> --isolated <downloaded structure file> --assembly <downloaded assembly file> --subject-chain A --relationship exact_protein --reference-id 'PDB:1D09 assembly 1' --expected-chains A,B,C,D,A-2,B-2,C-2,D-2,A-3,B-3,C-3,D-3 --atom-scope polymer_only --report-unresolved --out <output folder>
```

## Structure and sequence comparison (SF-CSA 1.1.0): 10 examples

10 ran and 0 failed.

### specificity-01 — Bacterial and human DHFR: same shape, but the sequence search misses the link

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Dihydrofolate reductase (folA); UniProt [P0ABQ4](https://www.uniprot.org/uniprotkb/P0ABQ4)
- **Compared with:** Dihydrofolate reductase (DHFR), Homo sapiens; UniProt [P00374](https://www.uniprot.org/uniprotkb/P00374)
- **Structure (query):** PDB [1RX2](https://www.rcsb.org/structure/1RX2) — X-ray Diffraction
- **Structure (compared):** PDB [1DRF](https://www.rcsb.org/structure/1DRF) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** The two enzymes fold almost the same way (TM-score 0.89), and in the structural alignment 25% of the 185 paired positions carry the same amino acid. The sequence search did not list human DHFR for the E. coli enzyme, or the reverse; it did find Bacillus subtilis DHFR (43.8% identical, reciprocal best hit). Here the structure sees a relationship that the sequence leg, at the engine's settings, does not.
- **Limits:** Two crystal chains and a 20-chain panel only. DIAMOND ran at the engine's default sensitivity; a more sensitive setting was not tried, so the miss may be a sensitivity setting rather than true absence. The engine label depends on our declaration that both are DHFRs. A shared fold does not show that the two bind drugs alike.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-02 — Bacterial and human thioredoxin: same small fold, sequence leg finds other relatives instead

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Thioredoxin 1 (trxA); UniProt [P0AA25](https://www.uniprot.org/uniprotkb/P0AA25)
- **Compared with:** Thioredoxin (TXN), Homo sapiens; UniProt [P10599](https://www.uniprot.org/uniprotkb/P10599)
- **Structure (query):** PDB [2TRX](https://www.rcsb.org/structure/2TRX) — X-ray Diffraction
- **Structure (compared):** PDB [1ERT](https://www.rcsb.org/structure/1ERT) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** The two thioredoxins superpose closely (TM-score 0.88, 1.7 Å average distance over 105 positions), with 27% identical residues in the structural alignment. The sequence leg did not pair E. coli thioredoxin 1 with human thioredoxin directly: its best human match was the mitochondrial thioredoxin TXN2 (38.0% identical, reciprocal best hit), a different human gene.
- **Limits:** Two crystal chains only. Which human gene is 'the' counterpart of E. coli thioredoxin is not settled by one search of reviewed entries; the engine itself labels the human TXN2 pairing an ortholog candidate that needs independent evidence.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-03 — Whale myoglobin and human haemoglobin alpha: the globin fold without a sequence match

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Physeter macrocephalus
- **Protein:** Myoglobin (MB); UniProt [P02185](https://www.uniprot.org/uniprotkb/P02185)
- **Compared with:** Hemoglobin subunit alpha (HBA1; HBA2), Homo sapiens; UniProt [P69905](https://www.uniprot.org/uniprotkb/P69905)
- **Structure (query):** PDB [1A6M](https://www.rcsb.org/structure/1A6M) — X-ray Diffraction
- **Structure (compared):** PDB [2HHB](https://www.rcsb.org/structure/2HHB) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** The globin fold matches almost exactly (TM-score 0.93; 26% identical residues across 146 aligned positions). The sequence leg did not link sperm whale myoglobin to human haemoglobin alpha in either direction; each instead found its own kind in other species (for example human myoglobin, 84.7% identical to the whale protein).
- **Limits:** One chain of the four-chain haemoglobin is used, so how alpha and beta chains pack together is not examined. Oxygen-binding behaviour is not measured or transferred.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-04 — Hen and phage lysozyme: the same job, but neither fold nor sequence links them here

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Gallus gallus
- **Protein:** Lysozyme C (hen egg-white lysozyme) (LYZ); UniProt [P00698](https://www.uniprot.org/uniprotkb/P00698)
- **Compared with:** Endolysin (T4 lysozyme) (e), Enterobacteria phage T4; UniProt [P00720](https://www.uniprot.org/uniprotkb/P00720)
- **Structure (query):** PDB [193L](https://www.rcsb.org/structure/193L) — X-ray Diffraction
- **Structure (compared):** PDB [2LZM](https://www.rcsb.org/structure/2LZM) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** Foldseek aligned only 32 positions between the two lysozymes, covering 25% of the hen enzyme, and the length-scaled TM-score was 0.17, below the 0.5 same-fold threshold. No sequence hit links them. The engine therefore reports the pair as unresolved: by these two measures the two enzymes are not detectably related, even though they do the same job.
- **Limits:** A low score from one structural tool does not prove two proteins are unrelated; distant similarity in a small part of the structure can be missed. Shared enzyme activity is from the literature, not computed here.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-05 — Bacterial and human triosephosphate isomerase: sequence and structure agree

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Triosephosphate isomerase (tpiA); UniProt [P0A858](https://www.uniprot.org/uniprotkb/P0A858)
- **Compared with:** Triosephosphate isomerase (TPI1), Homo sapiens; UniProt [P60174](https://www.uniprot.org/uniprotkb/P60174)
- **Structure (query):** PDB [1TRE](https://www.rcsb.org/structure/1TRE) — X-ray Diffraction
- **Structure (compared):** PDB [1HTI](https://www.rcsb.org/structure/1HTI) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** Both legs agree. The structures superpose closely (TM-score 0.95, 45% identical residues over 250 positions), and the sequence search finds each enzyme as the other's best match (46.2% identical over 91.4% of the E. coli chain, reciprocal best hit). A reciprocal best hit plus a whole-chain fold match plus the same declared group is the combination for which the engine raises its label to 'probable_same_function'.
- **Limits:** 'Probable same function' rests on our declaration that both are TIMs plus the two computed legs; it is not an activity measurement. Each crystal holds two chains; only chain A is compared.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-06 — Adenylate kinase from two bacteria: strong sequence match, shape changed by a bound ligand

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Bacillus subtilis (strain: 168)
- **Protein:** Adenylate kinase (adk); UniProt [P16304](https://www.uniprot.org/uniprotkb/P16304)
- **Compared with:** Adenylate kinase (adk), Escherichia coli; UniProt [P69441](https://www.uniprot.org/uniprotkb/P69441)
- **Structure (query):** PDB [1P3J](https://www.rcsb.org/structure/1P3J) — X-ray Diffraction
- **Structure (compared):** PDB [4AKE](https://www.rcsb.org/structure/4AKE) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** The sequence leg is clear: 47.0% identical over the full length, reciprocal best hits. The structural alignment covers the whole chain (217 positions) with TM-score 0.65, still a same-fold match, but the average distance between paired positions is 7.2 Å, far larger than for the other close pairs. The engine labels the pair 'probable_same_function'.
- **Limits:** The large distance is consistent with the ligand-bound versus ligand-free states reported by the papers, but SF-CSA does not model motion or measure which state is which; it records only that the declared structure class is a single extracted chain.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-07 — Bacterial MoaD and human ubiquitin: a shared fold with no sequence trace

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Molybdopterin synthase sulfur carrier subunit (MoaD) (moaD); UniProt [P30748](https://www.uniprot.org/uniprotkb/P30748)
- **Compared with:** Ubiquitin (UniProt label: polyubiquitin-C) (UBC), Homo sapiens; UniProt [P0CG48](https://www.uniprot.org/uniprotkb/P0CG48)
- **Structure (query):** PDB [1FMA](https://www.rcsb.org/structure/1FMA) — X-ray Diffraction
- **Structure (compared):** PDB [1UBQ](https://www.rcsb.org/structure/1UBQ) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** Foldseek pairs almost the whole of both proteins (86 positions, TM-score 0.58, a same-fold match), yet only 13% of the aligned residues are identical, and the sequence leg finds no link at all. The engine labels the pair 'structural_analogy_only' because we declared different protein groups for them. A side observation: human ubiquitin is encoded by several genes with identical sequence, so the engine could not single out one reciprocal best hit for it.
- **Limits:** The evolutionary link is the papers' argument, not something this run tests. The ubiquitin accession label (P0CG48, polyubiquitin-C) is one of several identical choices.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-08 — Subtilisin and trypsin: the same catalytic trick on unrelated scaffolds

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Bacillus amyloliquefaciens (strain: not stated in PDB header)
- **Protein:** Subtilisin BPN' (apr); UniProt [P00782](https://www.uniprot.org/uniprotkb/P00782)
- **Compared with:** Trypsin (cationic, serine protease 1) (PRSS1), Bos taurus; UniProt [P00760](https://www.uniprot.org/uniprotkb/P00760)
- **Structure (query):** PDB [2ST1](https://www.rcsb.org/structure/2ST1) — X-ray Diffraction
- **Structure (compared):** PDB [2PTN](https://www.rcsb.org/structure/2PTN) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** Neither leg links them. Foldseek matched only 19 positions (6% of subtilisin; length-scaled TM-score 0.05), and the sequence search found no hit between them. Each found its own family instead: subtilisin found Subtilisin E of B. subtilis (86.5% identical); trypsin found chymotrypsin and other mammalian serine proteases.
- **Limits:** The shared catalytic triad is from the literature; SF-CSA does not inspect active-site residues, so it cannot see the convergence.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-09 — CheY and Spo0F: two bacterial switches with one fold and little shared sequence

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Escherichia coli (strain: K-12)
- **Protein:** Chemotaxis protein CheY (cheY); UniProt [P0AE67](https://www.uniprot.org/uniprotkb/P0AE67)
- **Compared with:** Sporulation response regulator Spo0F (spo0F), Bacillus subtilis; UniProt [P06628](https://www.uniprot.org/uniprotkb/P06628)
- **Structure (query):** PDB [3CHY](https://www.rcsb.org/structure/3CHY) — X-ray Diffraction
- **Structure (compared):** PDB [1NAT](https://www.rcsb.org/structure/1NAT) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** The structures match well (TM-score 0.87; 25% identical residues across 119 positions). The sequence leg did not pair the two directly. Spo0F found nine E. coli regulatory proteins and CheY found one B. subtilis protein (CheV), but none of those cross-species best hits was reciprocal, so the engine names no counterpart by sequence.
- **Limits:** Receiver domains are a large family; a same-fold match here does not mean the two switch the same pathways. 1NAT is the metal-free wild-type Spo0F structure.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

### specificity-10 — GFP and the OmpF porin: two barrels that are not related

- **Engine:** SF-CSA, version 1.1.0
- **Organism:** Aequorea victoria
- **Protein:** Green fluorescent protein (GFP); UniProt [P42212](https://www.uniprot.org/uniprotkb/P42212)
- **Compared with:** Outer membrane porin F (OmpF) (ompF), Escherichia coli; UniProt [P02931](https://www.uniprot.org/uniprotkb/P02931)
- **Structure (query):** PDB [1EMA](https://www.rcsb.org/structure/1EMA) — X-ray Diffraction
- **Structure (compared):** PDB [2OMF](https://www.rcsb.org/structure/2OMF) — X-ray Diffraction
- **Status:** ran, exit code 0
- **Result:** Neither leg links them. The best structural alignment has a length-scaled TM-score of 0.15 and an average distance of 20.7 Å between paired positions, which is no fold match, and no sequence hit joins them. The engine leaves the pair unresolved, as expected for a control.
- **Limits:** GFP glows by itself and OmpF sits in a membrane; neither fact is examined by this module.

Command, rewritten to public package commands (replace each `<...>` with your own file):

```bash
sf-csa build-manifests --spec <campaign file> --out <output folder>
sf-csa validate --queries <target manifest> --databases <database manifest>
sf-csa run --queries <target manifest> --databases <database manifest> --output <output folder>
sf-csa verify --output <output folder> --databases <database manifest>
```

## Machine-readable summary

The next line is a machine-readable copy of the counts in the table above.

<!-- worked-examples-summary {"date":"2026-12-01","schema":"worked_examples_summary/1","totals":{"cards":60,"failed":1,"ran":59},"workflows":{"assembly":{"cards":10,"engine":"AssemblyContext","engine_version":"0.1.0","failed":0,"membrane_class_ran":{},"prototype_scope_cards":0,"ran":10},"functional":{"cards":10,"engine":"SiteContext","engine_version":"0.1.0","failed":0,"membrane_class_ran":{},"prototype_scope_cards":0,"ran":10},"membrane":{"cards":10,"engine":"Membrane Orientor (memorient)","engine_version":"0.3.0","failed":0,"membrane_class_ran":{"alpha-helical":7,"beta-barrel":3},"prototype_scope_cards":0,"ran":10},"quality":{"cards":10,"engine":"StructQC","engine_version":"0.1.0","failed":1,"membrane_class_ran":{},"prototype_scope_cards":0,"ran":9},"specificity":{"cards":10,"engine":"SF-CSA","engine_version":"1.1.0","failed":0,"membrane_class_ran":{},"prototype_scope_cards":0,"ran":10},"state":{"cards":10,"engine":"StateAtlas","engine_version":"0.2.0","failed":0,"membrane_class_ran":{},"prototype_scope_cards":10,"ran":10}}} -->
