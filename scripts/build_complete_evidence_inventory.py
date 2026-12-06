from pathlib import Path
import sqlite3
import pandas as pd

OUT = Path("results/pharmacology")

DB = (
    Path.home()
    / "ResearchDatabases/ChEMBL/chembl_36"
    / "chembl_36/chembl_36_sqlite/chembl_36.db"
)

conn = sqlite3.connect(
    DB.as_uri() + "?mode=ro",
    uri=True
)

review = pd.read_csv(
    OUT / "assay_pair_preliminary_review.csv"
)

documents = sorted(
    review["document_chembl_id"].unique()
)

assays = sorted(
    set(review["PIM2_assay_id"])
    | set(review["PIM3_assay_id"])
)

doc_marks = ",".join("?" for _ in documents)
assay_marks = ",".join("?" for _ in assays)

docs = pd.read_sql_query(
    f"""
    SELECT *
    FROM docs
    WHERE chembl_id IN ({doc_marks})
    """,
    conn,
    params=documents
)

metadata = pd.read_sql_query(
    f"""
    SELECT
        a.*,
        d.chembl_id AS document_chembl_id,
        t.chembl_id AS target_chembl_id,
        t.pref_name AS target_name,
        t.organism AS target_organism
    FROM assays a
    LEFT JOIN docs d ON a.doc_id = d.doc_id
    LEFT JOIN target_dictionary t ON a.tid = t.tid
    WHERE a.chembl_id IN ({assay_marks})
    """,
    conn,
    params=assays
)

assert docs["chembl_id"].is_unique
assert metadata["chembl_id"].is_unique

docs.to_csv(
    OUT / "all_paired_source_documents.csv",
    index=False
)

metadata.to_csv(
    OUT / "all_paired_assay_metadata.csv",
    index=False
)

source_fields = [
    "chembl_id",
    "title",
    "year",
    "doi",
    "patent_id",
    "pubmed_id",
    "doc_type"
]

review = review.merge(
    docs[source_fields],
    left_on="document_chembl_id",
    right_on="chembl_id",
    how="left",
    validate="many_to_one"
)

lookup = metadata.set_index("chembl_id")

for target in ["PIM2", "PIM3"]:

    key = review[f"{target}_assay_id"]

    for field in [
        "confidence_score",
        "target_chembl_id",
        "document_chembl_id",
        "assay_organism"
    ]:

        review[f"{target}_{field}"] = (
            key.map(lookup[field])
        )

review["target_assignments_match"] = (
    review["PIM2_target_chembl_id"].eq("CHEMBL4523")
    & review["PIM3_target_chembl_id"].eq("CHEMBL5407")
)

review["document_assignments_match"] = (
    review["PIM2_document_chembl_id"].eq(
        review["document_chembl_id"]
    )
    & review["PIM3_document_chembl_id"].eq(
        review["document_chembl_id"]
    )
)

review["both_confidence_9"] = (
    review["PIM2_confidence_score"].eq(9)
    & review["PIM3_confidence_score"].eq(9)
)

review["primary_protocol_verified"] = False
review["benchmark_eligible"] = False

review.to_csv(
    OUT / "complete_assay_evidence_inventory.csv",
    index=False
)

print("\n=== COMPLETE SOURCE INVENTORY ===")

print("Required documents:", len(documents))
print("Recovered documents:", len(docs))
print("Required assays:", len(assays))
print("Recovered assays:", len(metadata))

print("\n=== SOURCE DOCUMENT TYPES ===")
print(docs["doc_type"].value_counts().to_string())

print("\n=== ASSAY CONFIDENCE SCORES ===")
print(
    metadata["confidence_score"]
    .value_counts()
    .sort_index()
    .to_string()
)

print("\n=== ASSAY GROUP VALIDATION ===")

print("Total groups:", len(review))

print(
    "Target assignment matches:",
    review["target_assignments_match"].sum()
)

print(
    "Document assignment matches:",
    review["document_assignments_match"].sum()
)

print(
    "Groups with both confidence scores 9:",
    review["both_confidence_9"].sum()
)

print(
    "Comparisons in confidence-9 groups:",
    review.loc[
        review["both_confidence_9"],
        "compound_pairs"
    ].sum()
)

print("\n=== TOP SOURCE DOCUMENTS ===")

print(review[[
    "review_group",
    "compound_pairs",
    "doc_type",
    "year",
    "doi",
    "patent_id",
    "PIM2_confidence_score",
    "PIM3_confidence_score"
]].head(15).to_string(index=False))

print("\nValidated benchmark pairs: 0")

conn.close()

print("\nCOMPLETE ASSAY EVIDENCE INVENTORY READY")
