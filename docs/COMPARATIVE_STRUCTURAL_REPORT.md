# Comparative Structural Analysis of Human PIM2 and PIM3

## Research objective

Investigate structural conservation and local chemical
differences between human PIM2 and PIM3 kinases that
may motivate hypotheses about differential inhibitor activity.

## Reference structures

- PIM2: UniProt Q9P1W9, experimental PDB 4X7Q.
- PIM3: UniProt Q86V86, AlphaFold model v6.
- Experimental reference ligand: 3YR.

## Computational methodology

- Reference acquisition and checksum validation.
- Structural quality control.
- Sequence-to-structure residue mapping.
- Deposited annotation cross-validation.
- Global BLOSUM62 sequence alignment.
- Alpha-carbon structural superposition.
- Heavy-atom ligand-contact analysis.
- Extended binding-pocket characterization.
- Comparative side-chain geometry.
- Scripted molecular visualization using PyMOL.

## Quantitative results

| Metric | Result |
|---|---|
| Paired sequence identity | 59.871% |
| Stable residue correspondences | 307 |
| Chain A aligned CA pairs | 217 |
| Chain B aligned CA pairs | 243 |
| Chain A RMSD | 0.8374 A |
| Chain B RMSD | 0.8210 A |
| Conserved observed first-shell residues | 20/20 |
| Nonconserved outer-shell residue pairs | 10 |
| Residue-level geometry comparisons | 107 |

## Structural interpretation

The observed immediate inhibitor-contact environment
is highly conserved between PIM2 and PIM3.

Ten nonconserved residue pairs were identified in the
observed 5-8 A ligand neighborhood.

L120/E127 and F47/Y55 demonstrated directionally
consistent differences in minimum side-chain reference
distance across both experimental chain comparisons.

## Molecular figures

![Structural superposition](../results/molecular_figures/PIM2_PIM3_kinase_core.png)

![Conserved contacts](../results/molecular_figures/PIM2_conserved_contact_shell.png)

![Extended binding pocket](../results/molecular_figures/PIM2_extended_pocket_clean.png)

![Priority candidates](../results/molecular_figures/PIM2_priority_candidates.png)

![Side-chain geometry](../results/figures/PIM2_PIM3_sidechain_geometry.png)

## Working hypothesis

Differences in surrounding residue chemistry, local
geometry or conformational dynamics may contribute
to differential inhibitor activity, subject to
experimental validation.

## Scientific limitations

- PIM3 is represented by a predicted structure.
- Experimental chains are not independent replicates.
- K40 has incomplete experimental side-chain coordinates.
- Unresolved residues limit pocket characterization.
- Distance thresholds are exploratory.
- Side-chain distances depend on amino acid composition.
- The reference ligand position is experimental for PIM2 only.
- No PIM3 ligand pose has been validated.
- No binding affinity or selectivity mechanism is established.
- No molecular docking has yet been performed.

## Next research phase

Experimental inhibitor activity curation,
pharmacological benchmarking, docking validation
and subsequent comparative inhibitor analysis.
