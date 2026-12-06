from pathlib import Path
import sqlite3
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"

DB = (
    Path.home()
    / "ResearchDatabases/ChEMBL/chembl_36"
    / "chembl_36/chembl_36_sqlite/chembl_36.db"
)

conn = sqlite3.connect(
    DB.as_uri() + "?mode=ro",
    uri=True
)

conn.execute("PRAGMA query_only = ON")

pairs = pd.read_csv(
    OUT / "same_document_activity_pairs.csv"
)

inventory = pd.read_csv(
    OUT / "expanded_activity_review_queue.csv",
    low_memory=False
)

activity_ids = sorted(
    set(pairs["PIM2_activity_id"].astype(int))
    | set(pairs["PIM3_activity_id"].astype(int))
)

results = []

print("\n=== LOCAL ACTIVITY RECONCILIATION ===")

for start in range(0, len(activity_ids), 400):

    batch = activity_ids[start:start+400]

    placeholders = ",".join(
        ["?"] * len(batch)
    )

    result = pd.read_sql_query(
        f"""
        SELECT
            ac.activity_id,
            ac.standard_value,
            ac.standard_units,
            ac.standard_type,
            ac.standard_relation,
            ac.potential_duplicate,
            ac.data_validity_comment,
            a.chembl_id AS assay_chembl_id,
            d.chembl_id AS document_chembl_id,
            m.chembl_id AS molecule_chembl_id,
            t.chembl_id AS target_chembl_id,
            a.confidence_score
        FROM activities ac
        LEFT JOIN assays a
            ON ac.assay_id = a.assay_id
        LEFT JOIN docs d
            ON ac.doc_id = d.doc_id
        LEFT JOIN molecule_dictionary m
            ON ac.molregno = m.molregno
        LEFT JOIN target_dictionary t
            ON a.tid = t.tid
        WHERE ac.activity_id IN ({placeholders})
        """,
        conn,
        params=batch
    )

    results.append(result)

    print(
        "Processed:",
        min(start + len(batch), len(activity_ids)),
        "/",
        len(activity_ids),
        flush=True
    )

local = pd.concat(
    results,
    ignore_index=True
)

assert local["activity_id"].is_unique

original = inventory[
    inventory["activity_id"].isin(activity_ids)
].copy()

assert original["activity_id"].is_unique

assert len(original) == len(activity_ids)

audit = original.merge(
    local,
    on="activity_id",
    how="left",
    suffixes=("_api", "_local"),
    indicator=True,
    validate="one_to_one"
)

audit["record_found"] = audit["_merge"].eq("both")

fields = [
    "standard_units",
    "standard_type",
    "standard_relation",
    "assay_chembl_id",
    "document_chembl_id",
    "molecule_chembl_id",
    "target_chembl_id"
]

for field in fields:

    audit[field + "_match"] = (
        audit[field + "_api"]
        .eq(audit[field + "_local"])
    ).fillna(False)

audit["value_match"] = np.isclose(
    pd.to_numeric(
        audit["standard_value_api"],
        errors="coerce"
    ),
    pd.to_numeric(
        audit["standard_value_local"],
        errors="coerce"
    ),
    rtol=1e-8,
    atol=0,
    equal_nan=False
)

match_columns = [
    field + "_match"
    for field in fields
] + ["value_match"]

audit["local_basic_qc_pass"] = (
    pd.to_numeric(
        audit["potential_duplicate_local"],
        errors="coerce"
    ).ne(1)
    & audit["data_validity_comment_local"]
        .fillna("")
        .astype(str)
        .str.strip()
        .eq("")
)

audit["reconciliation_pass"] = (
    audit["record_found"]
    & audit[match_columns].all(axis=1)
    & audit["local_basic_qc_pass"]
)

audit.to_csv(
    OUT / "local_activity_reconciliation.csv",
    index=False
)

audit.loc[
    ~audit["reconciliation_pass"]
].to_csv(
    OUT / "activity_reconciliation_discrepancies.csv",
    index=False
)

status = audit.set_index(
    "activity_id"
)["reconciliation_pass"]

pairs["PIM2_local_match"] = (
    pairs["PIM2_activity_id"]
    .map(status)
    .fillna(False)
)

pairs["PIM3_local_match"] = (
    pairs["PIM3_activity_id"]
    .map(status)
    .fillna(False)
)

pairs["both_activities_reconciled"] = (
    pairs["PIM2_local_match"]
    & pairs["PIM3_local_match"]
)

pairs["benchmark_eligible"] = False

pairs.to_csv(
    OUT / "reconciled_activity_pairs.csv",
    index=False
)

print("\n=== RECONCILIATION SUMMARY ===")

print("Required activity records:", len(activity_ids))
print("Recovered local records:", len(local))
print("Matching activity values:", audit["value_match"].sum())
print("Fully reconciled records:",
      audit["reconciliation_pass"].sum())

print("Discrepant records:",
      (~audit["reconciliation_pass"]).sum())

print("Candidate compound pairs:", len(pairs))

print("Pairs with both records reconciled:",
      pairs["both_activities_reconciled"].sum())

print("Validated benchmark pairs: 0")

conn.close()

print("\nACTIVITY RECONCILIATION COMPLETE")
