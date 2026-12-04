from pathlib import Path
from Bio.PDB import MMCIFParser
import numpy as np
import pandas as pd
import json

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "binding_pocket"
OUT.mkdir(parents=True, exist_ok=True)

parser = MMCIFParser(QUIET=True)

structure = parser.get_structure(
    "PIM2",
    ROOT / "data/raw/structures/PIM2_4X7Q.cif"
)

mapping = pd.read_csv(
    RESULTS / "residue_mapping_validated.csv"
)

stable = pd.read_csv(
    RESULTS / "comparative_alignment"
    / "stable_residue_correspondence.csv"
)

confidence = pd.read_csv(
    RESULTS / "PIM3_residue_confidence.csv"
)

records = []
summaries = []

def heavy_atoms(residue):
    return [
        atom for atom in residue.get_atoms()
        if atom.element.upper() not in {"H", "D"}
    ]

for chain_id in ["A", "B"]:

    chain = structure[0][chain_id]

    ligands = [
        residue for residue in chain
        if residue.resname == "3YR"
    ]

    assert len(ligands) == 1

    ligand = ligands[0]
    lig_atoms = heavy_atoms(ligand)

    lig_xyz = np.array([
        atom.coord for atom in lig_atoms
    ])

    chain_map = mapping[
        (mapping["gene"] == "PIM2") &
        (mapping["chain"] == chain_id)
    ]

    chain_records = []

    for row in chain_map.itertuples(index=False):

        insertion = (
            str(row.insertion_code)
            if pd.notna(row.insertion_code)
            else " "
        )

        rid = (
            " ",
            int(row.structure_position),
            insertion or " "
        )

        if rid not in chain:
            continue

        residue = chain[rid]
        atoms = heavy_atoms(residue)

        if not atoms:
            continue

        xyz = np.array([
            atom.coord for atom in atoms
        ])

        distances = np.linalg.norm(
            xyz[:, None, :] - lig_xyz[None, :, :],
            axis=2
        )

        minimum = float(distances.min())

        if minimum > 5.0:
            continue

        i, j = np.unravel_index(
            distances.argmin(),
            distances.shape
        )

        record = {
            "PIM2_chain": chain_id,
            "PIM2_position": int(
                row.canonical_position
            ),
            "PIM2_aa": row.canonical_aa,
            "minimum_distance_A": minimum,
            "closest_protein_atom": atoms[i].name,
            "closest_ligand_atom": lig_atoms[j].name,
            "within_4A": minimum <= 4.0,
            "within_5A": True
        }

        chain_records.append(record)

    df = pd.DataFrame(chain_records)

    df = df.merge(
        stable,
        on=["PIM2_position", "PIM2_aa"],
        how="left",
        validate="one_to_one"
    )

    df = df.merge(
        confidence[
            ["position", "pLDDT"]
        ].rename(columns={
            "position": "PIM3_position",
            "pLDDT": "PIM3_pLDDT"
        }),
        on="PIM3_position",
        how="left",
        validate="many_to_one"
    )

    df = df.sort_values(
        "minimum_distance_A"
    )

    records.append(df)

    summary = {
        "chain": chain_id,
        "ligand": "3YR",
        "ligand_heavy_atoms": len(lig_atoms),
        "contact_residues_4A": int(
            df["within_4A"].sum()
        ),
        "contact_residues_5A": len(df),
        "stable_PIM3_correspondences": int(
            df["PIM3_position"].notna().sum()
        ),
        "identical_pairs_5A": int(
            df["identical"].eq(True).sum()
        ),
        "nonidentical_pairs_5A": int(
            df["identical"].eq(False).sum()
        )
    }

    summaries.append(summary)

    print(f"\n=== PIM2 CHAIN {chain_id} ===")

    for key, value in summary.items():
        print(f"{key}: {value}")

    print("\nLigand-contact residues:")

    print(df[[
        "PIM2_position",
        "PIM2_aa",
        "PIM3_position",
        "PIM3_aa",
        "minimum_distance_A",
        "PIM3_pLDDT",
        "identical"
    ]].round(3).to_string(index=False))

    df.to_csv(
        OUT / f"chain_{chain_id}_3YR_contacts.csv",
        index=False
    )

combined = pd.concat(
    records, ignore_index=True
)

combined.to_csv(
    OUT / "all_3YR_contact_residues.csv",
    index=False
)

(OUT / "contact_summary.json").write_text(
    json.dumps(summaries, indent=2),
    encoding="utf-8"
)

print("\n=== RESIDUE 253 CONTACT CHECK ===")

candidate = combined[
    combined["PIM2_position"] == 253
]

if candidate.empty:
    print("Residue 253 not detected within 5 A")
    print("of 3YR in either same-chain analysis.")
else:
    print(candidate.to_string(index=False))

print("\nLIGAND CONTACT MAPPING COMPLETE")
