from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"

df = pd.read_csv(
    OUT / "chembl_enriched_activity.csv"
)

source_types = {
    "CHEMBL2046384": "primary_research_candidate",
    "CHEMBL3102815": "primary_research_candidate",
    "CHEMBL3638421": "patent",
    "CHEMBL3745712": "primary_research_candidate",
    "CHEMBL4028814": "primary_research_candidate",
    "CHEMBL4330088": "review_candidate",
    "CHEMBL5444388": "secondary_database",
    "CHEMBL5445981": "secondary_database",
    "CHEMBL5446079": "secondary_database",
    "CHEMBL5465560": "secondary_database",
    "CHEMBL5532678": "review_candidate"
}

df["source_category"] = (
    df["document_chembl_id"]
    .map(source_types)
    .fillna("unclassified")
)

df["potential_repeated_measurement"] = (
    df.duplicated(
        subset=[
            "compound",
            "target",
            "standard_type",
            "value_nM"
        ],
        keep=False
    )
)

df["functional_assay_flag"] = (
    df["assay_type"].eq("F")
)

df["primary_review_priority"] = (
    df["source_category"].eq(
        "primary_research_candidate"
    )
    & df["confidence_score"].eq(9)
    & df["target_metadata_match"].eq(True)
    & df["document_metadata_match"].eq(True)
    & df["assay_type"].eq("B")
)

df["eligible_for_validated_benchmark"] = False

df.to_csv(
    OUT / "chembl_classified_evidence.csv",
    index=False
)

priority = df[
    df["primary_review_priority"]
].copy()

priority.to_csv(
    OUT / "primary_source_review_queue.csv",
    index=False
)

print("\n=== SOURCE CLASSIFICATION ===")

print(
    df["source_category"]
    .value_counts()
    .to_string()
)

print("\n=== PRIORITY PRIMARY SOURCE RECORDS ===")

print(priority[[
    "compound",
    "target",
    "standard_type",
    "value_nM",
    "document_chembl_id",
    "doi"
]].to_string(index=False))

print("\n=== ASSAY DESCRIPTIONS ===")

for row in priority.itertuples(index=False):

    print(
        f"\n{row.compound} | {row.target} | "
        f"{row.standard_type} | {row.value_nM} nM"
    )

    print("Assay:", row.assay_chembl_id)
    print("Description:", row.description)

print("\nTotal records:", len(df))

print(
    "Priority primary-source records:",
    len(priority)
)

print(
    "Potential repeated measurements:",
    df["potential_repeated_measurement"].sum()
)

print(
    "Functional assay records:",
    df["functional_assay_flag"].sum()
)

print("\nEVIDENCE CLASSIFICATION COMPLETE")
