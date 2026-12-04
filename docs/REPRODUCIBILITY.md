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
