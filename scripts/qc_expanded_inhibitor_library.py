from pathlib import Path
import hashlib
import json
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]

RAW = ROOT / "data/raw/chembl_expanded"
OUT = ROOT / "results/pharmacology"

df = pd.read_csv(
    OUT / "expanded_chembl_activity_inventory.csv",
    low_memory=False
)

manifest = pd.read_csv(
    OUT / "expanded_chembl_manifest.csv"
)

print("\n=== SOURCE INTEGRITY CHECK ===")

page_records = []

for target, group in manifest.groupby("target"):

    group = group.sort_values("filename")

    count = 0
    totals = set()
    expected_offset = 0

    for row in group.itertuples(index=False):

        path = RAW / row.filename
        raw = path.read_bytes()

        actual_hash = hashlib.sha256(raw).hexdigest()

        assert actual_hash == row.sha256, (
            f"Checksum mismatch: {row.filename}"
        )

        payload = json.loads(raw)
        records = payload["activities"]
        meta = payload["page_meta"]

        assert meta["offset"] == expected_offset

        totals.add(meta["total_count"])

        expected_offset += len(records)
        count += len(records)

        page_records.extend(records)

        print(
            f"PASS | {row.filename} | "
            f"{len(records)} records"
        )

    assert len(totals) == 1
    assert count == next(iter(totals))

    assert meta.get("next") is None

    print(
        f"PAGINATION PASS | {target} | "
        f"{count} records"
    )

assert len(page_records) == len(df)

assert sorted(
    str(r["activity_id"]) for r in page_records
) == sorted(df["activity_id"].astype(str))

print("\n=== ACTIVITY RECORD INTEGRITY ===")

expected_targets = {
    "PIM2": "CHEMBL4523",
    "PIM3": "CHEMBL5407"
}

df["valid_target"] = (
    df["target"].map(expected_targets)
    == df["target_chembl_id"]
)

df["value_nM"] = pd.to_numeric(
    df["standard_value"],
    errors="coerce"
)

df["valid_value"] = (
    np.isfinite(df["value_nM"])
    & df["value_nM"].gt(0)
)

df["duplicate_activity_id"] = (
    df["activity_id"].duplicated(keep=False)
)

df["valid_measurement"] = (
    df["standard_type"].eq("IC50")
    & df["standard_units"].eq("nM")
    & df["standard_relation"].eq("=")
    & df["assay_type"].eq("B")
)

for col in [
    "potential_duplicate",
    "data_validity_comment"
]:
    if col not in df.columns:
        df[col] = pd.NA

df["potential_duplicate_flag"] = (
    pd.to_numeric(
        df["potential_duplicate"],
        errors="coerce"
    ).eq(1)
)

df["validity_warning"] = (
    df["data_validity_comment"]
    .fillna("")
    .astype(str)
    .str.strip()
    .ne("")
)

df["basic_qc_pass"] = (
    df["valid_target"]
    & df["valid_value"]
    & df["valid_measurement"]
    & ~df["duplicate_activity_id"]
    & ~df["potential_duplicate_flag"]
    & ~df["validity_warning"]
    & df["assay_chembl_id"].notna()
    & df["document_chembl_id"].notna()
    & df["molecule_chembl_id"].notna()
)

df["eligible_for_validated_benchmark"] = False

df.to_csv(
    OUT / "expanded_activity_qc.csv",
    index=False
)

clean = df[df["basic_qc_pass"]].copy()

clean.to_csv(
    OUT / "expanded_activity_review_queue.csv",
    index=False
)

pim2 = set(
    clean.loc[
        clean["target"].eq("PIM2"),
        "molecule_chembl_id"
    ]
)

pim3 = set(
    clean.loc[
        clean["target"].eq("PIM3"),
        "molecule_chembl_id"
    ]
)

shared = sorted(pim2 & pim3)

pd.DataFrame({
    "molecule_chembl_id": shared,
    "review_status": "assay_matching_pending"
}).to_csv(
    OUT / "shared_inhibitors_after_qc.csv",
    index=False
)

print("\n=== EXPANDED QC SUMMARY ===")

print("Total activity records:", len(df))
print("Duplicate activity IDs:",
      df["duplicate_activity_id"].sum())
print("Potential duplicate flags:",
      df["potential_duplicate_flag"].sum())
print("Database validity warnings:",
      df["validity_warning"].sum())
print("Basic QC passed:", len(clean))
print("Flagged records:", len(df) - len(clean))
print("PIM2 compounds after QC:", len(pim2))
print("PIM3 compounds after QC:", len(pim3))
print("Shared compounds after QC:", len(shared))
print("Unique assays:",
      clean["assay_chembl_id"].nunique())
print("Unique documents:",
      clean["document_chembl_id"].nunique())

print("\nEXPANDED DATASET QC COMPLETE")
