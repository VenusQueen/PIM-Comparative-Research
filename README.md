# Comparative Structural Pharmacology of Human PIM2 and PIM3

## Research overview

An independent computational research project investigating
structural differences between human PIM2 and PIM3 kinases
and their potential relationship to inhibitor activity.

## Current findings

Initial reference acquisition, provenance verification,
structural quality control, sequence mapping and confidence
analysis have been completed.

| Metric | PIM2 Chain A | PIM2 Chain B | PIM3 Chain A |
|---|---:|---:|---:|
| Canonical residues | 311 | 311 | 326 |
| Mapped residues | 217 | 243 | 326 |
| Sequence coverage | 69.775% | 78.135% | 100% |
| Aligned identity | 100% | 100% | 100% |

## Structural references

- PIM2: UniProt Q9P1W9, PDB 4X7Q.
- PIM3: UniProt Q86V86, AlphaFold AF-Q86V86-F1 v6.

## PIM3 structural confidence

![PIM3 confidence profile](results/figures/PIM3_confidence_profile.png)

The predicted structure has a median pLDDT of 97.19.
All residues with pLDDT below 70 are concentrated in
terminal regions 1-32 and 297-326.

## Documentation

- [Structural QC report](docs/STRUCTURAL_QC_REPORT.md)
- [Sequence provenance](docs/sequence_provenance.csv)
- [Structure provenance](docs/structure_provenance.csv)

## Research milestones

- [x] Reference sequence acquisition
- [x] Reference structure acquisition
- [x] Data provenance verification
- [x] Preliminary structural QC
- [x] Sequence-to-structure mapping
- [x] Structural confidence visualization
- [ ] Deposited annotation cross-check
- [ ] Binding-pocket validation
- [ ] Comparative structural alignment
- [ ] Experimental assay curation
- [ ] Docking protocol validation
- [ ] Comparative inhibitor analysis
- [ ] Statistical benchmarking

## Scientific limitations

Experimental and predicted structures represent different
forms of evidence. Pairwise residue mapping requires
confirmation against deposited structural annotations.

Binding-pocket suitability remains unvalidated.

No docking, inhibitor ranking, selectivity predictions or
experimental activity measurements have been generated.

## Data availability

External reference datasets are excluded from version control.
Source URLs and SHA256 fingerprints are recorded in the
provenance manifests.

## Author

Tasnim Ansari

Independent research in computational biology,
structural pharmacology and drug discovery.

## Reproducibility and licensing

- [Reproducibility instructions](docs/REPRODUCIBILITY.md)
- [Data licensing and attribution](docs/DATA_LICENSING.md)

## Comparative structural analysis (v0.2.0)

### Key findings

- Overall paired sequence identity: 59.871%.
- Stable residue correspondences: 307.
- PIM2 Chain A vs PIM3 CA RMSD: 0.8374 A.
- PIM2 Chain B vs PIM3 CA RMSD: 0.8210 A.
- All 20 observed first-shell ligand-contact residues are conserved.
- Ten nonconserved outer-shell residue pairs were identified.
- 107 exploratory residue-level geometry comparisons completed.

### Structural superposition

![Kinase structural comparison](results/molecular_figures/PIM2_PIM3_kinase_core.png)

Experimental PIM2 and aligned predicted PIM3 structures.
Low-confidence PIM3 terminal regions are hidden for display.

### Binding-pocket characterization

![Binding pocket](results/molecular_figures/PIM2_extended_pocket_clean.png)

Green: conserved contact residues.
Gold: nonconserved outer-shell residues.
Orange: experimentally resolved PIM2-bound 3YR inhibitor.

### Quantitative comparison

![Pocket comparison](results/figures/PIM2_PIM3_pocket_comparison.png)

![Side-chain geometry](results/figures/PIM2_PIM3_sidechain_geometry.png)

### Research report

[Comparative structural analysis](docs/COMPARATIVE_STRUCTURAL_REPORT.md)

### Current interpretation

The observed immediate inhibitor-contact region is highly
conserved. Differences in the surrounding chemical
environment motivate further pharmacological investigation.

These findings are exploratory. No docking, binding-affinity
prediction or experimentally validated selectivity mechanism
has been established.


### Additional structural evidence

#### PIM3 structural confidence

![Structural confidence](results/figures/PIM3_confidence_profile.png)

Residue-level AlphaFold confidence used to assess
structural reliability.

#### Residue-level structural deviations

![Structural deviations](results/figures/PIM2_PIM3_structural_deviations.png)

Comparative alpha-carbon deviations following
rigid-body structural superposition.

#### Conserved inhibitor-contact residues

![Conserved contacts](results/molecular_figures/PIM2_conserved_contact_shell.png)

The 20 observed first-shell PIM2 ligand-contact
residues are conserved at corresponding PIM3 positions.

#### Candidate residue visualization

![Candidate residues](results/molecular_figures/PIM2_priority_candidates.png)

Selected nonconserved residues for exploratory
structural and pharmacological investigation.

These candidates do not represent experimentally
validated determinants of inhibitor selectivity.
