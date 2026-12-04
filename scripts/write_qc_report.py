from pathlib import Path
import json
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
DOCS.mkdir(exist_ok=True)

structure_qc = json.load(open(RESULTS / "structure_qc_summary.json", encoding="utf-8"))
sequence_qc = json.load(open(RESULTS / "sequence_structure_qc.json", encoding="utf-8"))
low_conf = pd.read_csv(RESULTS / "PIM3_low_confidence_residues.csv")

def pct(n, d):
    return round(100 * n / d, 2) if d else 0.0

regions = []
positions = low_conf["position"].tolist()
for pos in positions:
    if not regions or pos != regions[-1][-1] + 1:
        regions.append([pos])
    else:
        regions[-1].append(pos)

region_lines = []
for r in regions:
    region_lines.append(f"- Residues {r[0]}-{r[-1]} ({len(r)} residues)")

seq_records = {(r["gene"], r["chain"]): r for r in sequence_qc}

pim2A = seq_records[("PIM2", "A")]
pim2B = seq_records[("PIM2", "B")]
pim3A = seq_records[("PIM3", "A")]

pim3_plddt = structure_qc["PIM3"]["plddt_summary"]

report = f"""# Structural QC Report: Human PIM2 vs PIM3

## Scope
This report summarizes the initial structural quality-control stage for a comparative computational study of human PIM2 and PIM3 kinases.

## Reference assets
- **PIM2 sequence**: UniProt Q9P1W9
- **PIM3 sequence**: UniProt Q86V86
- **PIM2 structure**: PDB 4X7Q (experimental X-ray structure)
- **PIM3 structure**: AlphaFold AF-Q86V86-F1 model v6 (predicted)

## Initial structural observations

### PIM2 (4X7Q)
- Total atoms: {structure_qc["PIM2"]["total_atom_count"]}
- Chains: {len(structure_qc["PIM2"]["chains"])}
- Unique hetero residues: {", ".join(sorted(set(x["resname"] for x in structure_qc["PIM2"]["ligands_and_other_hetero"])))}

**Chain A**
- Mapped residues: {pim2A["mapped_residues"]}/{pim2A["canonical_length"]}
- Sequence coverage: {pim2A["sequence_coverage_percent"]}%
- Sequence identity across mapped residues: {pim2A["aligned_identity_percent"]}%
- Sequence mismatches: {len(pim2A["sequence_mismatches"])}

**Chain B**
- Mapped residues: {pim2B["mapped_residues"]}/{pim2B["canonical_length"]}
- Sequence coverage: {pim2B["sequence_coverage_percent"]}%
- Sequence identity across mapped residues: {pim2B["aligned_identity_percent"]}%
- Sequence mismatches: {len(pim2B["sequence_mismatches"])}

**Interpretation**
- Chain B currently appears to be the stronger candidate for initial receptor preparation because it has greater observed coverage than Chain A.
- Both observed PIM2 chains are incomplete relative to the canonical sequence.

### PIM3 (AF-Q86V86-F1)
- Total atoms: {structure_qc["PIM3"]["total_atom_count"]}
- Chains: {len(structure_qc["PIM3"]["chains"])}

**Chain A**
- Mapped residues: {pim3A["mapped_residues"]}/{pim3A["canonical_length"]}
- Sequence coverage: {pim3A["sequence_coverage_percent"]}%
- Sequence identity across mapped residues: {pim3A["aligned_identity_percent"]}%
- Sequence mismatches: {len(pim3A["sequence_mismatches"])}

### PIM3 pLDDT summary
- Mean pLDDT: {pim3_plddt["mean"]}
- Median pLDDT: {pim3_plddt["median"]}
- Minimum pLDDT: {pim3_plddt["min"]}
- Maximum pLDDT: {pim3_plddt["max"]}
- Very high confidence residues (>=90): {pim3_plddt["high_confidence_residues_ge_90"]} ({pct(pim3_plddt["high_confidence_residues_ge_90"], 326)}%)
- Confident residues (70-89.99): {pim3_plddt["confident_residues_70_to_89_99"]} ({pct(pim3_plddt["confident_residues_70_to_89_99"], 326)}%)
- Lower-confidence residues (<70): {pim3_plddt["low_confidence_residues_lt_70"]} ({pct(pim3_plddt["low_confidence_residues_lt_70"], 326)}%)

### Low-confidence regions in PIM3
{chr(10).join(region_lines)}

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
"""

out = DOCS / "STRUCTURAL_QC_REPORT.md"
out.write_text(report, encoding="utf-8")
print(f"Wrote: {out}")
