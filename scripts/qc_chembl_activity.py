from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/curated/pharmacology"
OUT = ROOT / "results/pharmacology"

OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(
    DATA / "chembl_activity_raw_inventory.csv",
    low_memory=False
)

required = [
    "activity_id",
    "compound",
    "target",
    "standard_type",
    "standard_value",
    "standard_units",
    "standard_relation",
    "assay_chembl_id",
    "document_chembl_id"
]

missing = [
    col for col in required
    if col not in df.columns
]

assert not missing, f"Missing columns: {missing}"

df["numeric_value"] = pd.to_numeric(
    df["standard_value"], errors="coerce"
)

unit_factors = {
    "pM": 0.001,
    "nM": 1.0,
    "uM": 1000.0,
    "mM": 1000000.0
}

df["value_nM"] = (
    df["numeric_value"] *
    df["standard_units"].map(unit_factors)
)

df["valid_endpoint"] = df["standard_type"].isin(
    ["IC50", "Ki", "Kd"]
)

df["valid_numeric_value"] = (
    np.isfinite(df["value_nM"]) &
    df["value_nM"].gt(0)
)

df["exact_measurement"] = (
    df["standard_relation"].eq("=")
)

df["duplicate_activity_id"] = (
    df["activity_id"].duplicated(keep=False)
)

df["has_assay_reference"] = (
    df["assay_chembl_id"].notna()
)

df["has_document_reference"] = (
    df["document_chembl_id"].notna()
)

for col in [
    "data_validity_comment",
    "potential_duplicate",
    "assay_type",
    "assay_description",
    "activity_comment"
]:
    if col not in df.columns:
        df[col] = pd.NA

df["validity_warning"] = (
    df["data_validity_comment"]
    .fillna("")
    .astype(str)
    .str.strip()
    .ne("")
)

df["potential_duplicate_flag"] = (
    pd.to_numeric(
        df["potential_duplicate"],
        errors="coerce"
    ).eq(1)
)

def classify(row):

    reasons = []

    if not row["valid_endpoint"]:
        reasons.append("unsupported_endpoint")

    if not row["valid_numeric_value"]:
        reasons.append("invalid_value_or_unit")

    if not row["exact_measurement"]:
        reasons.append("censored_or_nonexact")

    if row["duplicate_activity_id"]:
        reasons.append("duplicate_activity_id")

    if row["potential_duplicate_flag"]:
        reasons.append("potential_duplicate")

    if row["validity_warning"]:
        reasons.append("database_validity_warning")

    if not row["has_assay_reference"]:
        reasons.append("missing_assay")

    if not row["has_document_reference"]:
        reasons.append("missing_document")

    return ";".join(reasons) if reasons else "basic_qc_pass"

df["qc_status"] = df.apply(classify, axis=1)

df["eligible_for_assay_review"] = (
    df["qc_status"].eq("basic_qc_pass")
)

df["eligible_for_validated_benchmark"] = False

df.to_csv(
    OUT / "chembl_activity_qc.csv",
    index=False
)

review = df[
    df["eligible_for_assay_review"]
].copy()

review.to_csv(
    OUT / "chembl_activity_review_queue.csv",
    index=False
)

print("\n=== ACTIVITY QC SUMMARY ===")

print(
    df["qc_status"].value_counts().to_string()
)

print("\n=== ASSAY REVIEW QUEUE ===")

columns = [
    "compound",
    "target",
    "standard_type",
    "value_nM",
    "assay_type",
    "assay_chembl_id",
    "document_chembl_id"
]

print(
    review[columns].to_string(index=False)
)

print("\nTotal records:", len(df))
print("Basic QC passed:", len(review))
print("Flagged records:", len(df)-len(review))

print(
    "Unique assays:",
    review["assay_chembl_id"].nunique()
)

print(
    "Unique documents:",
    review["document_chembl_id"].nunique()
)

print("\nCHEMBL ACTIVITY QC COMPLETE")
