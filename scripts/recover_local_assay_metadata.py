from pathlib import Path
import sqlite3
import pandas as pd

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

review = pd.read_csv(
    OUT / "assay_pair_preliminary_review.csv"
)

priority = review[
    review["preliminary_status"].isin([
        "promising_pending_review",
        "ATP_conditions_pending"
    ])
].copy()

assay_ids = sorted(
    set(priority["PIM2_assay_id"])
    | set(priority["PIM3_assay_id"])
)

placeholders = ",".join(
    ["?"] * len(assay_ids)
)

metadata = pd.read_sql_query(
    f"""
    SELECT
        a.*,
        d.chembl_id AS document_chembl_id,
        d.title AS document_title,
        d.doi AS document_doi,
        d.patent_id AS document_patent_id,
        t.chembl_id AS target_chembl_id,
        t.pref_name AS target_name,
        t.organism AS target_organism,
        t.target_type AS target_type
    FROM assays a
    LEFT JOIN docs d
        ON a.doc_id = d.doc_id
    LEFT JOIN target_dictionary t
        ON a.tid = t.tid
    WHERE a.chembl_id IN ({placeholders})
    """,
    conn,
    params=assay_ids
)

assert metadata["chembl_id"].is_unique

metadata.to_csv(
    OUT / "local_chembl_priority_assays.csv",
    index=False
)

lookup = metadata.set_index("chembl_id")

records = []

print("\n=== LOCAL ASSAY METADATA RECOVERY ===")

for row in priority.itertuples(index=False):

    print("\n" + "=" * 65)

    print("Group:", row.review_group)
    print("Candidate pairs:", row.compound_pairs)

    for target, identifier in [
        ("PIM2", row.PIM2_assay_id),
        ("PIM3", row.PIM3_assay_id)
    ]:

        if identifier not in lookup.index:

            print("MISSING:", identifier)
            continue

        assay = lookup.loc[identifier]

        expected = {
            "PIM2": "CHEMBL4523",
            "PIM3": "CHEMBL5407"
        }[target]

        target_match = (
            assay["target_chembl_id"] == expected
        )

        document_match = (
            assay["document_chembl_id"]
            == row.document_chembl_id
        )

        records.append({
            "review_group": row.review_group,
            "target": target,
            "assay_chembl_id": identifier,
            "target_metadata_match": target_match,
            "document_metadata_match": document_match,
            "confidence_score":
                assay.get("confidence_score"),
            "benchmark_eligible": False
        })

        print("\nTARGET:", target)
        print("Assay:", identifier)
        print("Target match:", target_match)
        print("Document match:", document_match)

        for field in [
            "confidence_score",
            "assay_type",
            "assay_organism",
            "bao_format",
            "target_type",
            "description"
        ]:

            if field in assay.index:
                print(f"{field}: {assay[field]}")

audit = pd.DataFrame(records)

audit.to_csv(
    OUT / "local_priority_assay_audit.csv",
    index=False
)

print("\n=== METADATA RECOVERY SUMMARY ===")

print("Required assays:", len(assay_ids))
print("Recovered assays:", len(metadata))

print(
    "Target matches:",
    audit["target_metadata_match"].sum()
)

print(
    "Document matches:",
    audit["document_metadata_match"].sum()
)

print(
    "Confidence score 9:",
    audit["confidence_score"].eq(9).sum()
)

print(
    "Validated benchmark assays:",
    audit["benchmark_eligible"].sum()
)

conn.close()

print("\nLOCAL ASSAY METADATA RECOVERY COMPLETE")
