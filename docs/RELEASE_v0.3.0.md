# PIM Comparative Research v0.3.0

## Release scope

Comparative structural bioinformatics, experimental
pharmacology, cheminformatics and exploratory QSAR
analysis of human PIM2 and PIM3 kinases.

## Research accomplishments

- 3,977 ChEMBL activity records acquired.
- 881 candidate paired pharmacological comparisons.
- 1,762 activity records reconciled against ChEMBL 36.
- 51 source documents and 115 assay records recovered.
- 870 unique feature-ready molecular structures.
- 305 molecular scaffold groups in the feature-ready library.
- 2,048-bit Morgan molecular fingerprints.
- 16 molecular descriptors.
- 192 compounds investigated in AP001.
- 180 model fits across two QSAR experiments.
- 6,912 out-of-fold prediction records.
- 26 PNG and 20 SVG research figures in the local inventory.

## Structural findings

Comparative sequence alignment identified approximately
59.87% identity among aligned residue pairs.

Structural superposition identified close agreement
between the resolved experimental PIM2 kinase core
and the predicted PIM3 structure.

Twenty observed ligand-contact residues were conserved
between the two kinases in the analyzed binding shell.

Extended binding-pocket differences provide hypotheses
for subsequent molecular docking investigations.

## Experimental pharmacology

AP001 was examined against the original US8987457B2
patent assay protocol.

PIM2 and PIM3 were measured under different ATP
concentrations relative to their apparent ATP Km.

A hypothetical competitive-inhibition normalization
changed the apparent direction of kinase preference
for 105 of 192 compound comparisons.

These normalized values are sensitivity estimates,
not experimentally measured Ki values.

## Exploratory QSAR results

Experiment 002 uses connectivity-aware scaffold
validation and representation-grouped random validation.

All 192 compounds were retained.

Exact molecular connectivity and identical fingerprint
representations were separated across training and
testing partitions.

### Connectivity-aware scaffold validation

| Prediction target | Model | MAE | R-squared |
|---|---|---:|---:|
| PIM2 pIC50 | Ridge | 0.5043 | 0.3873 |
| PIM3 pIC50 | Ridge | 0.4571 | 0.4293 |
| Comparative delta pIC50 | Random forest | 0.1892 | 0.0991 |

Models shown above were selected retrospectively
according to scaffold-validation MAE.

Comparative potency prediction was substantially
less reliable than individual kinase prediction.

## Scientific limitations

- Compound-level patent reconciliation remains pending.
- Independent external validation remains pending.
- AP001 kinase assay conditions differ.
- The models predict assay-specific reported activity.
- Intrinsic molecular selectivity is not established.
- Hypothetical Ki values are not experimental measurements.
- PIM3 structural analysis relies on a predicted model.
- Molecular docking has not yet been performed.
- No strict experimental selectivity benchmark
  has been approved.

## Reproducibility

Original and revised QSAR experiments are preserved
separately.

Random seed: 42.

The workflow includes source provenance, chemical
standardization, feature generation, validation audits,
model evaluation and figure generation.

Historical environment snapshots are retained locally.

## Next research phase

1. Experimental PIM2 ligand redocking.
2. Docking protocol validation.
3. Comparative PIM2/PIM3 molecular docking.
4. Independent pharmacological validation.
5. Advanced ADME profiling.
6. Integrated manuscript preparation.

## Primary-source verification status

AP001 ATP normalization is an exploratory sensitivity
analysis conditional on the assumed assay parameters
and a competitive-inhibition model.

Independent verification of the original patent protocol
and compound-level activity transcription remains pending.

These results must not be interpreted as validated
intrinsic kinase selectivity or experimentally measured Ki.
