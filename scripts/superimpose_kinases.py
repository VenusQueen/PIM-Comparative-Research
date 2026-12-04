from pathlib import Path
from copy import deepcopy
from Bio.PDB import MMCIFParser, Superimposer, MMCIFIO
import numpy as np
import pandas as pd
import json

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
STRUCT = ROOT / "data/raw/structures"

OUT = RESULTS / "structural_superposition"
OUT.mkdir(parents=True, exist_ok=True)

mapping = pd.read_csv(
    RESULTS / "residue_mapping_validated.csv"
)

stable = pd.read_csv(
    RESULTS / "comparative_alignment"
    / "stable_residue_correspondence.csv"
)

parser = MMCIFParser(QUIET=True)

pim2 = parser.get_structure(
    "PIM2", STRUCT / "PIM2_4X7Q.cif"
)

pim3 = parser.get_structure(
    "PIM3", STRUCT / "PIM3_AF_Q86V86.cif"
)

def get_ca_map(gene, chain_id, structure):

    rows = mapping[
        (mapping["gene"] == gene) &
        (mapping["chain"] == chain_id)
    ]

    chain = structure[0][chain_id]
    result = {}

    for _, row in rows.iterrows():

        insertion = (
            str(row["insertion_code"])
            if pd.notna(row["insertion_code"])
            else " "
        )

        residue_id = (
            " ",
            int(row["structure_position"]),
            insertion or " "
        )

        if residue_id in chain:
            residue = chain[residue_id]

            if "CA" in residue:
                result[
                    int(row["canonical_position"])
                ] = residue["CA"]

    return result

ca3 = get_ca_map("PIM3", "A", pim3)

summaries = []

for chain in ["A", "B"]:

    ca2 = get_ca_map("PIM2", chain, pim2)

    pairs = []

    for row in stable.itertuples(index=False):

        i = int(row.PIM2_position)
        j = int(row.PIM3_position)

        if i in ca2 and j in ca3:
            pairs.append((i, j))

    for threshold in [0, 70, 90]:

        selected = [
            (i, j) for i, j in pairs
            if ca3[j].bfactor >= threshold
        ]

        assert len(selected) >= 3

        fixed = [ca2[i] for i, j in selected]
        moving = [ca3[j] for i, j in selected]

        x = np.array([
            atom.coord for atom in fixed
        ])

        y = np.array([
            atom.coord for atom in moving
        ])

        before = float(np.sqrt(
            np.mean(np.sum((x-y)**2, axis=1))
        ))

        sup = Superimposer()
        sup.set_atoms(fixed, moving)

        rotation, translation = sup.rotran

        transformed = y @ rotation + translation

        distances = np.linalg.norm(
            x-transformed, axis=1
        )

        after = float(np.sqrt(
            np.mean(distances**2)
        ))

        assert np.isclose(
            after, sup.rms, atol=1e-4
        )

        records = []

        for (i, j), distance in zip(
            selected, distances
        ):
            records.append({
                "PIM2_position": i,
                "PIM3_position": j,
                "PIM3_pLDDT": float(
                    ca3[j].bfactor
                ),
                "CA_distance_A": float(distance)
            })

        pd.DataFrame(records).to_csv(
            OUT / (
                f"chain_{chain}_"
                f"plddt_{threshold}_deviations.csv"
            ),
            index=False
        )

        aligned = deepcopy(pim3)

        sup.apply(list(aligned.get_atoms()))

        writer = MMCIFIO()
        writer.set_structure(aligned)

        writer.save(str(
            OUT / (
                f"PIM3_aligned_to_PIM2_{chain}_"
                f"plddt_{threshold}.cif"
            )
        ))

        result = {
            "PIM2_chain": chain,
            "PIM3_minimum_pLDDT": threshold,
            "available_CA_pairs": len(pairs),
            "fitted_CA_pairs": len(selected),
            "RMSD_before_A": round(before, 4),
            "RMSD_after_A": round(after, 4),
            "median_deviation_A": round(
                float(np.median(distances)), 4
            ),
            "maximum_deviation_A": round(
                float(np.max(distances)), 4
            )
        }

        summaries.append(result)

        print(
            f"\n=== CHAIN {chain} | "
            f"pLDDT >= {threshold} ==="
        )

        for key, value in result.items():
            print(f"{key}: {value}")

pd.DataFrame(summaries).to_csv(
    OUT / "superposition_summary.csv",
    index=False
)

(OUT / "superposition_summary.json").write_text(
    json.dumps(summaries, indent=2),
    encoding="utf-8"
)

print("\nSTRUCTURAL SUPERPOSITION COMPLETE")
print("Saved:", OUT)
