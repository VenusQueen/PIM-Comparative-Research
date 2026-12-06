from pathlib import Path
import pandas as pd
import numpy as np

OUT = Path("results/pharmacology")
CHEM = Path("results/cheminformatics")

pairs = pd.read_csv(
    OUT / "reconciled_activity_pairs.csv"
)

review = pd.read_csv(
    OUT / "primary_protocol_review_inventory.csv"
)

features = pd.read_csv(
    CHEM / "chemical_diversity_inventory.csv"
)

keys = [
    "document_chembl_id",
    "PIM2_assay_id",
    "PIM3_assay_id"
]

pairs = pairs.merge(
    review[keys + [
        "review_group",
        "doc_type",
        "both_confidence_9",
        "protocol_review_status"
    ]],
    on=keys,
    how="left",
    validate="many_to_one"
)

assert pairs["review_group"].notna().all()

joined = pairs.merge(
    features[[
        "molecule_chembl_id",
        "standardized_inchikey",
        "scaffold_group"
    ]],
    on="molecule_chembl_id",
    how="inner",
    validate="many_to_one"
)

joined = joined[
    joined["both_activities_reconciled"].eq(True)
].copy()

joined["PIM2_pIC50"] = (
    9 - np.log10(joined["PIM2_IC50_nM"])
)

joined["PIM3_pIC50"] = (
    9 - np.log10(joined["PIM3_IC50_nM"])
)

joined["delta_pIC50_PIM3_minus_PIM2"] = (
    joined["PIM3_pIC50"]
    - joined["PIM2_pIC50"]
)

records = []

for group, subset in joined.groupby("review_group"):

    scaffold_counts = (
        subset["scaffold_group"].value_counts()
    )

    record = {
        "review_group": group,
        "source_type": subset["doc_type"].iloc[0],
        "feature_ready_pairs": len(subset),
        "unique_compounds":
            subset["molecule_chembl_id"].nunique(),
        "scaffold_groups": len(scaffold_counts),
        "largest_scaffold_size":
            scaffold_counts.max(),
        "largest_scaffold_fraction":
            scaffold_counts.max() / len(subset),
        "PIM2_pIC50_std":
            subset["PIM2_pIC50"].std(),
        "PIM3_pIC50_std":
            subset["PIM3_pIC50"].std(),
        "delta_pIC50_std":
            subset[
                "delta_pIC50_PIM3_minus_PIM2"
            ].std(),
        "both_confidence_9":
            subset["both_confidence_9"].all(),
        "protocol_review_status":
            subset["protocol_review_status"].iloc[0],
        "training_approved": False
    }

    records.append(record)

result = pd.DataFrame(records)

result["exploratory_model_candidate"] = (
    result["unique_compounds"].ge(30)
    & result["scaffold_groups"].ge(5)
    & result["both_confidence_9"]
)

result = result.sort_values(
    "feature_ready_pairs",
    ascending=False
)

result.to_csv(
    OUT / "assay_specific_model_readiness.csv",
    index=False
)

joined["training_approved"] = False

joined.to_csv(
    OUT / "feature_activity_linkage.csv",
    index=False
)

print("\n=== FEATURE AND ACTIVITY LINKAGE ===")

print("Candidate activity pairs:", len(pairs))
print("Feature-linked pairs:", len(joined))
print("Unique linked compounds:",
      joined["molecule_chembl_id"].nunique())

print("\n=== ASSAY-SPECIFIC MODEL READINESS ===")

print(result[[
    "review_group",
    "feature_ready_pairs",
    "scaffold_groups",
    "largest_scaffold_fraction",
    "PIM2_pIC50_std",
    "PIM3_pIC50_std",
    "delta_pIC50_std",
    "exploratory_model_candidate"
]].head(15).round(4).to_string(index=False))

print("\n=== EXPLORATORY MODEL CANDIDATES ===")

print(result.loc[
    result["exploratory_model_candidate"],
    [
        "review_group",
        "unique_compounds",
        "scaffold_groups",
        "protocol_review_status"
    ]
].to_string(index=False))

print("\nTraining-approved compounds: 0")

print("\nMODEL READINESS ASSESSMENT COMPLETE")
