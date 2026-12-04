from pathlib import Path
from Bio import SeqIO, Align
from Bio.PDB import MMCIFParser, is_aa
from Bio.SeqUtils import seq1
import pandas as pd
import json

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

TARGETS = {
    "PIM2": {
        "fasta": "PIM2_Q9P1W9.fasta",
        "structure": "PIM2_4X7Q.cif"
    },
    "PIM3": {
        "fasta": "PIM3_Q86V86.fasta",
        "structure": "PIM3_AF_Q86V86.cif"
    }
}

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.match_score = 2
aligner.mismatch_score = -3
aligner.open_gap_score = -5
aligner.extend_gap_score = -0.5

parser = MMCIFParser(QUIET=True)

summary = []
mapping = []
confidence = []

for gene, files in TARGETS.items():

    canonical = str(SeqIO.read(
        RAW / "sequences" / files["fasta"], "fasta"
    ).seq)

    structure = parser.get_structure(
        gene, RAW / "structures" / files["structure"]
    )

    for chain in structure[0]:

        residues = [
            r for r in chain
            if r.id[0] == " " and is_aa(r, standard=True)
        ]

        if not residues:
            continue

        observed = "".join(
            seq1(r.resname) for r in residues
        )

        alignment = aligner.align(canonical, observed)[0]

        mapped = set()
        mismatches = []
        matches = 0

        for ref_idx, obs_idx in zip(
            alignment.indices[0],
            alignment.indices[1]
        ):
            if ref_idx < 0 or obs_idx < 0:
                continue

            ref_idx = int(ref_idx)
            obs_idx = int(obs_idx)

            residue = residues[obs_idx]
            position = ref_idx + 1
            mapped.add(position)

            match = canonical[ref_idx] == observed[obs_idx]

            if match:
                matches += 1
            else:
                mismatches.append({
                    "position": position,
                    "expected": canonical[ref_idx],
                    "observed": observed[obs_idx]
                })

            mapping.append({
                "gene": gene,
                "chain": chain.id,
                "canonical_position": position,
                "canonical_aa": canonical[ref_idx],
                "structure_position": residue.id[1],
                "insertion_code": residue.id[2].strip(),
                "structure_aa": observed[obs_idx],
                "match": match
            })

            if gene == "PIM3":
                if "CA" in residue:
                    score = float(residue["CA"].bfactor)

                    confidence.append({
                        "chain": chain.id,
                        "position": position,
                        "amino_acid": observed[obs_idx],
                        "pLDDT": score
                    })

        missing = sorted(
            set(range(1, len(canonical) + 1)) - mapped
        )

        record = {
            "gene": gene,
            "chain": chain.id,
            "canonical_length": len(canonical),
            "observed_residues": len(residues),
            "mapped_residues": len(mapped),
            "sequence_coverage_percent": round(
                100 * len(mapped) / len(canonical), 3
            ),
            "aligned_identity_percent": round(
                100 * matches / max(len(mapped), 1), 3
            ),
            "unmapped_observed_residues": (
                len(residues) - len(mapped)
            ),
            "missing_canonical_positions": missing,
            "sequence_mismatches": mismatches
        }

        summary.append(record)

        print("\n" + "=" * 50)
        print(gene, "Chain", chain.id)
        print("=" * 50)

        for key, value in record.items():
            print(f"{key}: {value}")

pd.DataFrame(mapping).to_csv(
    RESULTS / "residue_mapping.csv", index=False
)

pd.DataFrame(confidence).to_csv(
    RESULTS / "PIM3_residue_confidence.csv", index=False
)

with open(
    RESULTS / "sequence_structure_qc.json",
    "w", encoding="utf-8"
) as f:
    json.dump(summary, f, indent=2)

print("\nRESIDUE MAPPING COMPLETE")
print("Generated:")
print("  residue_mapping.csv")
print("  PIM3_residue_confidence.csv")
print("  sequence_structure_qc.json")
