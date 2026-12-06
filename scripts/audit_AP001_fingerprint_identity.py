from pathlib import Path
import numpy as np
import pandas as pd

from rdkit import DataStructs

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

audit = pd.read_csv(
    PHARM / "AP001_scaffold_split_audit.csv"
)

ap = ap.merge(
    audit[[
        "molecule_chembl_id",
        "test_fold",
        "max_training_similarity"
    ]],
    on="molecule_chembl_id",
    validate="one_to_one"
)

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

fps = [
    DataStructs.CreateFromBitString(
        "".join(str(int(bit)) for bit in row)
    )
    for row in X
]

records = []

for i in range(len(ap)):

    for j in range(i + 1, len(ap)):

        similarity = DataStructs.TanimotoSimilarity(
            fps[i], fps[j]
        )

        if similarity < 0.90:
            continue

        a = ap.iloc[i]
        b = ap.iloc[j]

        records.append({
            "compound_A": a["molecule_chembl_id"],
            "compound_B": b["molecule_chembl_id"],
            "inchikey_A": a["standardized_inchikey"],
            "inchikey_B": b["standardized_inchikey"],
            "scaffold_A": a["scaffold_group"],
            "scaffold_B": b["scaffold_group"],
            "fold_A": a["test_fold"],
            "fold_B": b["test_fold"],
            "tanimoto": similarity,
            "identical_fingerprint":
                bool(np.array_equal(X[i], X[j])),
            "cross_fold":
                a["test_fold"] != b["test_fold"],
            "same_connectivity_block":
                a["standardized_inchikey"].split("-")[0]
                == b["standardized_inchikey"].split("-")[0],
            "PIM2_pIC50_A": a["PIM2_pIC50"],
            "PIM2_pIC50_B": b["PIM2_pIC50"],
            "PIM3_pIC50_A": a["PIM3_pIC50"],
            "PIM3_pIC50_B": b["PIM3_pIC50"]
        })

result = pd.DataFrame(records)

result.to_csv(
    OUT / "AP001_high_similarity_pairs.csv",
    index=False
)

identical = result[
    result["identical_fingerprint"]
].copy()

cross = identical[
    identical["cross_fold"]
].copy()

cross.to_csv(
    OUT / "AP001_cross_fold_fingerprint_collisions.csv",
    index=False
)

print("\n=== FINGERPRINT IDENTITY AUDIT ===")

print("Compounds:", len(ap))
print("Pairs examined:", len(ap)*(len(ap)-1)//2)
print("Pairs with Tanimoto >= 0.90:", len(result))
print("Identical fingerprint pairs:", len(identical))
print("Cross-fold identical pairs:", len(cross))

print("\n=== CROSS-FOLD IDENTICAL REPRESENTATIONS ===")

print(cross.to_string(index=False))

print("\n=== IDENTICAL FINGERPRINT COMPOUNDS ===")

print(identical[[
    "compound_A",
    "compound_B",
    "fold_A",
    "fold_B",
    "same_connectivity_block",
    "cross_fold"
]].to_string(index=False))

print("\nAdditional model fits: 0")
print("Compounds removed: 0")

print("\nFINGERPRINT IDENTITY AUDIT COMPLETE")
