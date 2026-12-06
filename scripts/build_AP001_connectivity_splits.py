from pathlib import Path
import hashlib
import numpy as np
import pandas as pd

from rdkit import Chem, DataStructs
from sklearn.model_selection import GroupKFold

ROOT = Path(__file__).resolve().parents[1]
PHARM = ROOT / "results/pharmacology"
CHEM = ROOT / "results/cheminformatics"
OUT = ROOT / "results/machine_learning/PIM_QSAR_001"

df = pd.read_csv(
    PHARM / "feature_activity_linkage.csv"
)

ap = df[
    df["review_group"].eq("AP001")
].copy().reset_index(drop=True)

assert len(ap) == 192
assert ap["standardized_inchikey"].is_unique

with np.load(
    CHEM / "morgan_fingerprints.npz",
    allow_pickle=False
) as archive:

    ids = archive["compound_ids"]
    matrix = archive["fingerprints"]

lookup = {
    identifier: i
    for i, identifier in enumerate(ids)
}

X = matrix[[
    lookup[identifier]
    for identifier in ap["molecule_chembl_id"]
]]

assert X.shape == (192, 2048)

ap["connectivity_block"] = (
    ap["standardized_inchikey"]
    .str.split("-").str[0]
)

def achiral_scaffold(smiles):

    if smiles == "ACYCLIC":
        return "ACYCLIC"

    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        raise ValueError(
            f"Invalid scaffold: {smiles}"
        )

    Chem.RemoveStereochemistry(mol)

    return Chem.MolToSmiles(
        mol,
        canonical=True,
        isomericSmiles=False
    )

ap["achiral_scaffold"] = (
    ap["scaffold_group"]
    .map(achiral_scaffold)
)

ap["fingerprint_hash"] = [
    hashlib.sha256(
        np.packbits(row.astype(np.uint8)).tobytes()
    ).hexdigest()
    for row in X
]

# Union-find: keep related representations together

parent = list(range(len(ap)))

def find(i):

    while parent[i] != i:

        parent[i] = parent[parent[i]]
        i = parent[i]

    return i

def union(i, j):

    a = find(i)
    b = find(j)

    if a != b:
        parent[max(a, b)] = min(a, b)

for column in [
    "achiral_scaffold",
    "connectivity_block",
    "fingerprint_hash"
]:

    for _, subset in ap.groupby(column):

        indices = subset.index.tolist()

        for j in indices[1:]:
            union(indices[0], j)

ap["validation_group"] = [
    f"VG{find(i):03d}"
    for i in range(len(ap))
]

groups = ap["validation_group"].to_numpy()

assert len(set(groups)) >= 5

fps = [
    DataStructs.CreateFromBitString(
        "".join(str(int(bit)) for bit in row)
    )
    for row in X
]

cv = GroupKFold(n_splits=5)

coverage = np.zeros(len(ap), dtype=int)
records = []

print("\n=== CONNECTIVITY-AWARE GROUPING ===")

print("Compounds:", len(ap))
print("Original scaffold groups:",
      ap["scaffold_group"].nunique())
print("Achiral scaffold groups:",
      ap["achiral_scaffold"].nunique())
print("Connectivity-aware groups:",
      ap["validation_group"].nunique())

print("\n=== REVISED VALIDATION SPLITS ===")

for fold, (train, test) in enumerate(
    cv.split(X, groups=groups),
    start=1
):

    coverage[test] += 1

    for column in [
        "validation_group",
        "scaffold_group",
        "achiral_scaffold",
        "connectivity_block",
        "fingerprint_hash"
    ]:

        overlap = (
            set(ap.iloc[train][column])
            & set(ap.iloc[test][column])
        )

        assert not overlap, (
            f"Overlap in {column}, fold {fold}"
        )

    training_fps = [fps[i] for i in train]

    similarities = []

    for i in test:

        maximum = max(
            DataStructs.BulkTanimotoSimilarity(
                fps[i],
                training_fps
            )
        )

        similarities.append(maximum)

        records.append({
            "molecule_chembl_id":
                ap.loc[i, "molecule_chembl_id"],
            "test_fold": fold,
            "scaffold_group":
                ap.loc[i, "scaffold_group"],
            "achiral_scaffold":
                ap.loc[i, "achiral_scaffold"],
            "connectivity_block":
                ap.loc[i, "connectivity_block"],
            "validation_group":
                ap.loc[i, "validation_group"],
            "fingerprint_hash":
                ap.loc[i, "fingerprint_hash"],
            "max_training_similarity": maximum
        })

    assert max(similarities) < 1.0

    print(
        f"Fold {fold}: "
        f"train={len(train)}, "
        f"test={len(test)}, "
        f"groups={len(set(groups[test]))}, "
        f"max_similarity={max(similarities):.4f}, "
        f"identical_fingerprint_overlap=0"
    )

assert np.all(coverage == 1)

result = pd.DataFrame(records)

suspects = result[
    result["molecule_chembl_id"].isin([
        "CHEMBL3691916",
        "CHEMBL3691952"
    ])
]

assert len(suspects) == 2
assert suspects["test_fold"].nunique() == 1

result.to_csv(
    PHARM / "AP001_connectivity_aware_split_audit.csv",
    index=False
)

ap.to_csv(
    OUT / "AP001_connectivity_aware_groups.csv",
    index=False
)

print("\n=== PREVIOUS CROSS-FOLD PAIR ===")

print(suspects[[
    "molecule_chembl_id",
    "validation_group",
    "test_fold"
]].to_string(index=False))

print("\n=== FINAL VALIDATION AUDIT ===")

print("Test coverage:", len(result))
print("Cross-fold scaffold overlap: 0")
print("Cross-fold connectivity overlap: 0")
print("Cross-fold identical fingerprints: 0")

print("Compounds removed: 0")
print("Additional model fits: 0")

print("\nCONNECTIVITY-AWARE VALIDATION READY")
