from pathlib import Path
from Bio.PDB import MMCIFParser
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "binding_pocket"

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

missing = pd.read_csv(
    RESULTS / "annotation_audit"
    / "pdbx_unobs_or_zero_occ_atoms.csv"
)

missing = missing[
    (missing["polymer_flag"] == "Y") &
    (missing["PDB_model_num"] == 1)
].copy()

confidence = pd.read_csv(
    RESULTS / "PIM3_residue_confidence.csv"
)

def heavy_atoms(residue):
    return [
        a for a in residue.get_atoms()
        if a.element.upper() not in {"H", "D"}
    ]

all_records = []

for chain_id in ["A", "B"]:

    chain = structure[0][chain_id]

    ligands = [
        r for r in chain
        if r.resname == "3YR"
    ]

    assert len(ligands) == 1

    ligand_xyz = np.array([
        a.coord for a in heavy_atoms(ligands[0])
    ])

    rows = mapping[
        (mapping["gene"] == "PIM2") &
        (mapping["chain"] == chain_id)
    ]

    records = []

    for row in rows.itertuples(index=False):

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

        residue = chain[rid]
        atoms = heavy_atoms(residue)

        if not atoms:
            continue

        xyz = np.array([
            a.coord for a in atoms
        ])

        distance = float(np.linalg.norm(
            xyz[:, None, :] -
            ligand_xyz[None, :, :],
            axis=2
        ).min())

        if distance > 8:
            continue

        position = int(row.canonical_position)

        atom_records = missing[
            (missing["auth_asym_id"] == chain_id) &
            (missing["auth_seq_id"] ==
             int(row.structure_position))
        ]

        records.append({
            "PIM2_chain": chain_id,
            "PIM2_position": position,
            "PIM2_aa": row.canonical_aa,
            "distance_A": distance,
            "shell": (
                "First shell"
                if distance <= 5
                else "Outer shell"
            ),
            "missing_atom_records": len(atom_records),
            "missing_atom_names": ";".join(
                sorted(set(
                    atom_records["auth_atom_id"]
                    .astype(str)
                ))
            )
        })

    df = pd.DataFrame(records).merge(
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

    df = df.sort_values("distance_A")

    print(f"\n=== PIM2 CHAIN {chain_id} ===")

    for shell in ["First shell", "Outer shell"]:

        subset = df[df["shell"] == shell]

        print(f"\n{shell}")
        print("Total residues:", len(subset))
        print("Conserved:",
              subset["identical"].eq(True).sum())
        print("Nonconserved:",
              subset["identical"].eq(False).sum())
        print("Unmapped:",
              subset["PIM3_position"].isna().sum())
        print("Residues with missing atom records:",
              (subset["missing_atom_records"] > 0).sum())

    print("\nNONCONSERVED NEIGHBORHOOD RESIDUES")

    print(df[
        df["identical"].eq(False)
    ].round(3).to_string(index=False))

    print("\nFIRST-SHELL MISSING ATOM RECORDS")

    print(df[
        (df["shell"] == "First shell") &
        (df["missing_atom_records"] > 0)
    ].to_string(index=False))

    df.to_csv(
        OUT / f"chain_{chain_id}_extended_pocket.csv",
        index=False
    )

    all_records.append(df)

pd.concat(
    all_records, ignore_index=True
).to_csv(
    OUT / "extended_pocket_comparison.csv",
    index=False
)

print("\nEXTENDED POCKET ANALYSIS COMPLETE")
