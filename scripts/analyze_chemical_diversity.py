from pathlib import Path
from collections import Counter
import pandas as pd
import numpy as np

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/cheminformatics"

df = pd.read_csv(
    OUT / "molecular_descriptors.csv"
)

archive = np.load(
    OUT / "morgan_fingerprints.npz",
    allow_pickle=False
)

matrix = archive["fingerprints"]
ids = archive["compound_ids"]

assert matrix.shape == (len(df), 2048)

assert np.array_equal(
    ids,
    df["molecule_chembl_id"].to_numpy(dtype=str)
)

# Conventional Lipinski screening

df["MW_violation"] = df["MolWt"].gt(500)
df["LogP_violation"] = df["MolLogP"].gt(5)
df["HBD_violation"] = df["HBD"].gt(5)
df["HBA_violation"] = df["HBA"].gt(10)

violation_columns = [
    "MW_violation",
    "LogP_violation",
    "HBD_violation",
    "HBA_violation"
]

df["Lipinski_violations"] = (
    df[violation_columns].sum(axis=1)
)

df["Lipinski_zero_violations"] = (
    df["Lipinski_violations"].eq(0)
)

df["Veber_screen_pass"] = (
    df["TPSA"].le(140)
    & df["RotatableBonds"].le(10)
)

# Chemical scaffold families

df["scaffold_group"] = (
    df["scaffold_smiles"]
    .fillna("")
    .replace("", "ACYCLIC")
)

counts = (
    df["scaffold_group"]
    .value_counts()
    .rename_axis("scaffold_group")
    .reset_index(name="compound_count")
)

counts["fraction"] = (
    counts["compound_count"] / len(df)
)

counts.to_csv(
    OUT / "scaffold_family_summary.csv",
    index=False
)

df["scaffold_family_size"] = (
    df["scaffold_group"]
    .map(
        counts.set_index(
            "scaffold_group"
        )["compound_count"]
    )
)

# Fingerprint-based chemical similarity

fps = [
    DataStructs.CreateFromBitString(
        "".join(str(int(bit)) for bit in row)
    )
    for row in matrix
]

nearest_neighbors = []
all_similarities = []

for i, fp in enumerate(fps):

    similarities = np.asarray(
        DataStructs.BulkTanimotoSimilarity(
            fp, fps
        ),
        dtype=float
    )

    all_similarities.extend(
        similarities[i+1:]
    )

    similarities[i] = -1

    j = int(np.argmax(similarities))

    nearest_neighbors.append({
        "molecule_chembl_id": ids[i],
        "nearest_neighbor": ids[j],
        "nearest_neighbor_similarity":
            similarities[j]
    })

neighbors = pd.DataFrame(nearest_neighbors)

neighbors.to_csv(
    OUT / "nearest_neighbor_similarity.csv",
    index=False
)

df = df.merge(
    neighbors,
    on="molecule_chembl_id",
    validate="one_to_one"
)

df.to_csv(
    OUT / "chemical_diversity_inventory.csv",
    index=False
)

similarities = np.asarray(all_similarities)

assert len(similarities) == (
    len(df) * (len(df)-1) // 2
)

print("\n=== CHEMICAL SCAFFOLD SUMMARY ===")

print("Compounds:", len(df))
print("Scaffold groups:", len(counts))

print(
    "Singleton scaffold groups:",
    counts["compound_count"].eq(1).sum()
)

print(
    "Largest scaffold family:",
    counts["compound_count"].max()
)

print(
    "Compounds in top 10 scaffold groups:",
    counts.head(10)["compound_count"].sum()
)

print("\n=== MOLECULAR SIMILARITY ===")

print(
    "Pairwise comparisons:",
    len(similarities)
)

print(
    "Median pairwise similarity:",
    round(float(np.median(similarities)), 4)
)

print(
    "Median nearest-neighbor similarity:",
    round(
        neighbors[
            "nearest_neighbor_similarity"
        ].median(),
        4
    )
)

print(
    "Compounds with nearest neighbor >= 0.90:",
    neighbors[
        "nearest_neighbor_similarity"
    ].ge(0.90).sum()
)

print("\n=== DRUG-LIKENESS SCREEN ===")

print(
    "Zero Lipinski violations:",
    df["Lipinski_zero_violations"].sum()
)

print(
    "At most one Lipinski violation:",
    df["Lipinski_violations"].le(1).sum()
)

print(
    "Veber screening pass:",
    df["Veber_screen_pass"].sum()
)

print("\nTraining-approved compounds: 0")

print("\nCHEMICAL DIVERSITY ANALYSIS COMPLETE")
