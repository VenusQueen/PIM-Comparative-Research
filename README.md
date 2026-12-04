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
