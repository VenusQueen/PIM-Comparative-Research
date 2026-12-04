from pathlib import Path
from Bio.PDB import MMCIFParser
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "binding_pocket"

parser = MMCIFParser(QUIET=True)

pim2 = parser.get_structure(
    "PIM2",
    ROOT / "data/raw/structures/PIM2_4X7Q.cif"
)

evidence = pd.read_csv(
    OUT / "integrated_pocket_evidence.csv"
)

BACKBONE = {"N", "CA", "C", "O", "OXT"}

def sidechain_atoms(residue):
    return [
        atom for atom in residue.get_atoms()
        if atom.name not in BACKBONE
        and atom.element.upper() not in {"H", "D"}
    ]

def minimum_distance(atoms, ligand_xyz):
    if not atoms:
        return np.nan

    xyz = np.array([
        atom.coord for atom in atoms
    ])

    return float(np.linalg.norm(
        xyz[:, None, :] -
        ligand_xyz[None, :, :],
        axis=2
    ).min())

records = []

for chain_id in ["A", "B"]:

    pim3 = parser.get_structure(
        "PIM3",
        RESULTS / "structural_superposition" /
        f"PIM3_aligned_to_PIM2_{chain_id}_plddt_0.cif"
    )

    chain2 = pim2[0][chain_id]
    chain3 = pim3[0]["A"]

    ligands = [
        r for r in chain2
        if r.resname == "3YR"
    ]

    assert len(ligands) == 1

    ligand_xyz = np.array([
        a.coord for a in ligands[0].get_atoms()
        if a.element.upper() not in {"H", "D"}
    ])

    subset = evidence[
        (evidence["PIM2_chain"] == chain_id) &
        evidence["PIM3_position"].notna()
    ]

    for row in subset.itertuples(index=False):

        p2 = int(row.PIM2_position)
        p3 = int(row.PIM3_position)

        r2 = chain2[(" ", p2, " ")]
        r3 = chain3[(" ", p3, " ")]

        atoms2 = sidechain_atoms(r2)
        atoms3 = sidechain_atoms(r3)

        d2 = minimum_distance(
            atoms2, ligand_xyz
        )

        d3 = minimum_distance(
            atoms3, ligand_xyz
        )

        records.append({
            "PIM2_chain": chain_id,
            "PIM2_position": p2,
            "PIM2_aa": row.PIM2_aa,
            "PIM3_position": p3,
            "PIM3_aa": row.PIM3_aa,
            "shell": row.shell,
            "identical": row.identical,
            "PIM2_sidechain_atoms": len(atoms2),
            "PIM3_sidechain_atoms": len(atoms3),
            "PIM2_sidechain_distance_A": d2,
            "PIM3_reference_distance_A": d3,
            "distance_difference_A": d3-d2,
            "PIM3_pLDDT": row.PIM3_pLDDT,
            "PIM2_missing_atom_records":
                row.missing_atom_records,
            "comparison_status": (
                "Incomplete experimental coordinates"
                if row.missing_atom_records > 0
                else "Exploratory geometric comparison"
            )
        })

df = pd.DataFrame(records)

df.to_csv(
    OUT / "sidechain_geometry_comparison.csv",
    index=False
)

candidates = df[
    df["identical"].eq(False)
].copy()

candidates.to_csv(
    OUT / "nonconserved_sidechain_geometry.csv",
    index=False
)

print("\n=== NONCONSERVED SIDECHAIN GEOMETRY ===")

print(candidates[[
    "PIM2_chain",
    "PIM2_position",
    "PIM2_aa",
    "PIM3_position",
    "PIM3_aa",
    "PIM2_sidechain_distance_A",
    "PIM3_reference_distance_A",
    "distance_difference_A",
    "PIM2_missing_atom_records"
]].round(3).to_string(index=False))

print("\nTotal residue comparisons:", len(df))
print("Nonconserved comparisons:", len(candidates))

print("\nSIDECHAIN GEOMETRY ANALYSIS COMPLETE")
