# PIM Kinase Comparative Modeling | PIM1 / PIM2 / PIM3

## Current manuscript status (December 15, 2026)

**3,977 ChEMBL activity records · 881 paired activity comparisons · 870 descriptor-ready compounds · 144 docking runs · 180 model fits**

Developed an integrated computational framework investigating molecular docking reliability, structural uncertainty, chemical generalization and assay-dependent pharmacological interpretation across human PIM kinases. The expanded PIM1 crystallographic benchmark complements the earlier PIM2/PIM3 work.

Mapped 307 stable residue correspondences, analyzed 2,856 docked poses and independently verified 2,496 experimental-reference pose classifications. Evaluated representation-aware QSAR models, generating 6,912 out-of-fold predictions, and reconciled primary patent assay conditions to investigate ATP-dependent changes in apparent kinase preference.

Completed an integrated research manuscript, seven scientific figures, eight supplementary sections and a checksum-verified private evidence archive containing 110 unique files. Selected earlier figures, methods and aggregate results are available in this repository.

**Research status:** Computational investigation, structural validation, statistical modeling and reproducibility documentation completed. The integrated manuscript is undergoing internal scientific review in preparation for journal submission. Not yet submitted or peer reviewed.

**Scientific scope:** This computational study evaluates modeling reliability and assay-dependent pharmacological interpretation. It does not claim experimentally confirmed intrinsic kinase selectivity, validated drug candidates or therapeutic efficacy. External chemical generalization and matched biochemical experiments are potential extensions beyond the completed study.

[Research portfolio](https://venusqueen.github.io/research.html#research-progress)

## Historical public releases: PIM2/PIM3

The following sections document earlier public releases and their original scope. Historical limitations are retained for reproducibility; the updated manuscript status above supersedes earlier project-status statements. Newer unpublished results, figures, protocols and evidence files remain private.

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

## Initial structural-QC release milestones (historical)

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

The initial structural-QC release did not include docking, inhibitor ranking, selectivity predictions or experimental activity measurements. Later exploratory computational work is distinct from this historical release and does not establish experimentally validated selectivity.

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

These findings are exploratory. This structural-analysis release does not establish a validated docking or binding-affinity prediction workflow or an experimentally validated selectivity mechanism.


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

## v0.3.0: Pharmacology, Cheminformatics and QSAR

The comparative PIM2/PIM3 research workflow now extends
structural bioinformatics into experimental pharmacology,
molecular feature engineering and exploratory machine learning.

### Research highlights

- 3,977 ChEMBL activity records acquired.
- 881 paired pharmacological comparisons reconciled.
- 870 unique feature-ready molecular structures.
- 2,048-bit Morgan fingerprints and 16 molecular descriptors.
- 180 exploratory QSAR model fits.
- 6,912 out-of-fold prediction records.
- Connectivity-aware scaffold validation.

### Experimental ATP sensitivity

Under a hypothetical competitive-inhibition model,
105 of 192 AP001 comparisons reversed apparent kinase
preference following ATP normalization.

These estimates are not experimentally measured Ki values.

### Exploratory machine-learning performance

| Target | Model | Scaffold MAE | Scaffold R-squared |
|---|---|---:|---:|
| PIM2 pIC50 | Ridge | 0.5043 | 0.3873 |
| PIM3 pIC50 | Ridge | 0.4571 | 0.4293 |
| Comparative delta pIC50 | Random forest | 0.1892 | 0.0991 |

These models predict assay-specific reported activities.
Intrinsic kinase selectivity and independent external
generalization have not been established.

### Research figures

![Scaffold validation](results/figures/machine_learning/01_corrected_scaffold_performance.png)

![Validation sensitivity](results/figures/machine_learning/03_random_vs_scaffold_validation.png)

### Documentation

- [Release v0.3.0](docs/RELEASE_v0.3.0.md)
- [Pharmacology data attribution](docs/PHARMACOLOGY_DATA_ATTRIBUTION.md)
- [Environment specification](environment-v0.3.0.yml)

### Distribution scope

This release contains research software, documentation,
selected aggregate metrics and scientific figures.

Compound-level derived datasets, full source metadata,
molecular feature matrices and individual predictions
are retained locally pending redistribution review.

The published repository is therefore not a complete
standalone reproduction bundle.


## Primary-source verification status (historical release)

AP001 ATP normalization is an exploratory sensitivity
analysis conditional on the assumed assay parameters
and a competitive-inhibition model.

At the time of this public release, independent verification of the original patent protocol and compound-level activity transcription was pending. Primary patent assay conditions have since been reconciled for the manuscript; this historical section describes the earlier release and does not establish experimental confirmation of intrinsic selectivity.

These results must not be interpreted as validated
intrinsic kinase selectivity or experimentally measured Ki.
