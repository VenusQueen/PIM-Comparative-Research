from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"

df = pd.read_csv(
    OUT / "same_document_activity_pairs.csv"
)

keys = [
    "document_chembl_id",
    "PIM2_assay_id",
    "PIM3_assay_id"
]

records = []

for identifiers, group in df.groupby(keys):

    document, assay2, assay3 = identifiers

    ratios = group["PIM2_PIM3_ratio"]

    records.append({
        "document_chembl_id": document,
        "PIM2_assay_id": assay2,
        "PIM3_assay_id": assay3,
        "compound_pairs": len(group),
        "unique_compounds":
            group["molecule_chembl_id"].nunique(),
        "median_ratio": ratios.median(),
        "minimum_ratio": ratios.min(),
        "maximum_ratio": ratios.max(),
        "PIM3_10fold_lower":
            int(ratios.ge(10).sum()),
        "PIM2_10fold_lower":
            int(ratios.le(0.1).sum()),
        "PIM2_assay_description":
            group["PIM2_assay_description"].iloc[0],
        "PIM3_assay_description":
            group["PIM3_assay_description"].iloc[0],
        "assay_method_verified": False,
        "ATP_conditions_verified": False,
        "substrate_verified": False,
        "enzyme_construct_verified": False,
        "primary_source_verified": False,
        "benchmark_eligible": False,
        "review_status": "pending"
    })

result = pd.DataFrame(records)

result = result.sort_values(
    "compound_pairs",
    ascending=False
)

assert result["compound_pairs"].sum() == len(df)

result.insert(
    0,
    "review_group",
    [
        f"AP{i:03d}"
        for i in range(1, len(result)+1)
    ]
)

result.to_csv(
    OUT / "assay_pair_review_inventory.csv",
    index=False
)

print("\n=== ASSAY PAIR REVIEW INVENTORY ===")

print(result[[
    "review_group",
    "document_chembl_id",
    "PIM2_assay_id",
    "PIM3_assay_id",
    "compound_pairs",
    "median_ratio"
]].head(20).round(4).to_string(index=False))

print("\n=== TOP 5 ASSAY DESCRIPTIONS ===")

for row in result.head(5).itertuples(index=False):

    print("\nReview group:", row.review_group)
    print("Compound pairs:", row.compound_pairs)
    print("PIM2:", row.PIM2_assay_description)
    print("PIM3:", row.PIM3_assay_description)

print("\nTotal assay-pair groups:", len(result))
print("Total compound comparisons:", len(df))

print(
    "Comparisons covered by top 5 groups:",
    result.head(5)["compound_pairs"].sum()
)

print(
    "Comparisons covered by top 10 groups:",
    result.head(10)["compound_pairs"].sum()
)

print("\nASSAY PAIR INVENTORY COMPLETE")
