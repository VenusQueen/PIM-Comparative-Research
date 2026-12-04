# Reproducibility

## Environment

    conda env create -f environment.yml
    conda activate pim-research

An explicit Windows dependency lock is also provided.

## Execution order

    python scripts/download_references.py
    python scripts/inspect_structures.py
    python scripts/validate_residue_mapping.py
    python scripts/plot_confidence.py
    python scripts/write_qc_report.py

## Verification completed on 2026-12-04

- Reference integrity verification: 4/4 passed.
- Full local QC workflow: 5/5 scripts executed successfully.
- Independent fresh-download test: 4/4 passed.
- Freshly downloaded files matched original SHA256 hashes.

## Limitations

A fresh environment installation from the exported
environment specification has not yet been tested.

Upstream reference records may change. The downloader
rejects files that do not match the recorded checksums.

Structural annotation cross-checking, binding-pocket
validation and experimental assay benchmarking remain
pending.

## Comparative structural analysis (v0.2.0)

### Environment

Activate the primary computational environment:

    conda activate pim-research

### Reference acquisition and quality control

    python scripts/download_references.py
    python scripts/inspect_structures.py
    python scripts/validate_residue_mapping.py
    python scripts/plot_confidence.py
    python scripts/write_qc_report.py

### Residue mapping validation

    python scripts/audit_pdb_annotations.py
    python scripts/crosscheck_residue_annotations.py
    python scripts/resolve_mapping_discrepancies.py
    python scripts/finalize_residue_mapping.py

The validated residue mapping supersedes the preliminary
sequence-derived mapping for comparative analyses.

### Comparative sequence and structural analysis

    python scripts/compare_kinase_sequences.py
    python scripts/audit_alignment_ambiguity.py
    python scripts/superimpose_kinases.py
    python scripts/plot_structural_deviations.py

### Binding-pocket characterization

    python scripts/map_ligand_contacts.py
    python scripts/analyze_extended_pocket.py
    python scripts/integrate_pocket_evidence.py
    python scripts/plot_pocket_comparison.py
    python scripts/compare_sidechain_geometry.py
    python scripts/plot_sidechain_geometry.py

### Molecular visualization

Use the separate visualization environment containing
open-source PyMOL 3.1.0:

    conda activate pim-visualization

    python scripts/render_superposition.py
    python scripts/render_binding_pocket.py
    python scripts/refine_pocket_figures.py

### Data and output management

Raw reference structures, aligned coordinate exports
and PyMOL session files are retained locally.

Analysis scripts, derived numerical results, research
figures and methodological documentation are retained
in the public repository.

### Reproducibility status

Individual analysis stages were executed successfully.
A complete clean-environment reproduction of the expanded
workflow remains pending.

No molecular docking or experimental pharmacological
validation has yet been completed.
