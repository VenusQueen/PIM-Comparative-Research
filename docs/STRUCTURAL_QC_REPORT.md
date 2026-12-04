# Structural QC Report: Human PIM2 vs PIM3

## Scope
This report summarizes the initial structural quality-control stage for a comparative computational study of human PIM2 and PIM3 kinases.

## Reference assets
- **PIM2 sequence**: UniProt Q9P1W9
- **PIM3 sequence**: UniProt Q86V86
- **PIM2 structure**: PDB 4X7Q (experimental X-ray structure)
- **PIM3 structure**: AlphaFold AF-Q86V86-F1 model v6 (predicted)

## Initial structural observations

### PIM2 (4X7Q)
- Total atoms: 3680
- Chains: 2
- Unique hetero residues: 3YR, PO4

**Chain A**
- Mapped residues: 217/311
- Sequence coverage: 69.775%
- Sequence identity across mapped residues: 100.0%
- Sequence mismatches: 0

**Chain B**
- Mapped residues: 243/311
- Sequence coverage: 78.135%
- Sequence identity across mapped residues: 100.0%
- Sequence mismatches: 0

**Interpretation**
- Chain B currently appears to be the stronger candidate for initial receptor preparation because it has greater observed coverage than Chain A.
- Both observed PIM2 chains are incomplete relative to the canonical sequence.

### PIM3 (AF-Q86V86-F1)
- Total atoms: 2529
- Chains: 1

**Chain A**
- Mapped residues: 326/326
- Sequence coverage: 100.0%
- Sequence identity across mapped residues: 100.0%
- Sequence mismatches: 0

### PIM3 pLDDT summary
- Mean pLDDT: 84.468
- Median pLDDT: 97.19
- Minimum pLDDT: 25.75
- Maximum pLDDT: 98.94
- Very high confidence residues (>=90): 244 (74.85%)
- Confident residues (70-89.99): 20 (6.13%)
- Lower-confidence residues (<70): 62 (19.02%)

### Low-confidence regions in PIM3
- Residues 1-32 (32 residues)
- Residues 297-326 (30 residues)

**Interpretation**
- Most low-confidence residues are concentrated in terminal regions.
- The central kinase region is likely more structurally reliable than the termini, but binding-pocket confidence has not yet been explicitly validated.

## Current methodological conclusions
1. All mapped residues show 100% identity to the canonical sequences.
2. PIM2 is represented by an experimental but incomplete structure.
3. PIM3 is represented by a complete predicted structure with strong overall confidence.
4. These two structures are **not equivalent forms of evidence**, so later comparative docking results must be interpreted cautiously.

## Important limitations
- PIM2 crystallographic B-factors must not be interpreted as pLDDT.
- Residue mapping was performed with pairwise sequence alignment and should be cross-checked against deposited mmCIF annotations.
- Binding-pocket geometry has not yet been validated.
- No docking, inhibitor ranking, or selectivity prediction has been performed.
- No measured activity has been generated in this repository; all future computational outputs must be clearly distinguished from experimental assay data.

## Generated files
- `results/structure_qc_summary.json`
- `results/sequence_structure_qc.json`
- `results/residue_mapping.csv`
- `results/PIM3_residue_confidence.csv`
- `results/PIM3_low_confidence_residues.csv`
- `results/figures/PIM3_confidence_profile.png`
- `results/figures/PIM3_confidence_profile.svg`
