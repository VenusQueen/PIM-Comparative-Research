from pathlib import Path
from urllib.request import urlopen
from datetime import datetime, timezone
import hashlib
import json
import time
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"
RAW = ROOT / "data/raw/chembl_metadata"

RAW.mkdir(parents=True, exist_ok=True)

BASE = "https://www.ebi.ac.uk/chembl/api/data"

df = pd.read_csv(
    OUT / "chembl_activity_review_queue.csv"
)

manifest = []
failures = []

def retrieve(resource, identifier):

    url = f"{BASE}/{resource}/{identifier}.json"

    with urlopen(url, timeout=60) as response:
        raw = response.read()

    filename = f"{resource}_{identifier}.json"

    (RAW / filename).write_bytes(raw)

    manifest.append({
        "resource": resource,
        "identifier": identifier,
        "file": filename,
        "url": url,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "retrieved_utc": datetime.now(
            timezone.utc
        ).isoformat()
    })

    time.sleep(0.3)

    return json.loads(raw)

assays = []
documents = []

for identifier in sorted(
    df["assay_chembl_id"].dropna().unique()
):

    try:
        record = retrieve("assay", identifier)

        assays.append({
            "assay_chembl_id": identifier,
            "metadata_target_id":
                record.get("target_chembl_id"),
            "metadata_document_id":
                record.get("document_chembl_id"),
            "metadata_assay_type":
                record.get("assay_type"),
            "confidence_score":
                record.get("confidence_score"),
            "confidence_description":
                record.get("confidence_description"),
            "description":
                record.get("description"),
            "assay_organism":
                record.get("assay_organism"),
            "bao_label":
                record.get("bao_label"),
            "relationship_type":
                record.get("relationship_type")
        })

        print(
            "ASSAY PASS:",
            identifier,
            "confidence:",
            record.get("confidence_score")
        )

    except Exception as exc:

        failures.append({
            "resource": "assay",
            "identifier": identifier,
            "error": str(exc)
        })

        print("ASSAY FAILED:", identifier, exc)

for identifier in sorted(
    df["document_chembl_id"].dropna().unique()
):

    try:
        record = retrieve("document", identifier)

        documents.append({
            "document_chembl_id": identifier,
            "title": record.get("title"),
            "journal": record.get("journal"),
            "year": record.get("year"),
            "doi": record.get("doi"),
            "pubmed_id": record.get("pubmed_id"),
            "document_type": record.get("doc_type")
        })

        print("DOCUMENT PASS:", identifier)

    except Exception as exc:

        failures.append({
            "resource": "document",
            "identifier": identifier,
            "error": str(exc)
        })

        print("DOCUMENT FAILED:", identifier, exc)

pd.DataFrame(manifest).to_csv(
    OUT / "chembl_metadata_manifest.csv",
    index=False
)

if assays:
    pd.DataFrame(assays).to_csv(
        OUT / "chembl_assay_metadata.csv",
        index=False
    )

if documents:
    pd.DataFrame(documents).to_csv(
        OUT / "chembl_document_metadata.csv",
        index=False
    )

if failures:

    pd.DataFrame(failures).to_csv(
        OUT / "chembl_metadata_failures.csv",
        index=False
    )

    print("METADATA RETRIEVAL INCOMPLETE")
    raise SystemExit(1)

merged = df.merge(
    pd.DataFrame(assays),
    on="assay_chembl_id",
    how="left",
    validate="many_to_one"
)

merged = merged.merge(
    pd.DataFrame(documents),
    on="document_chembl_id",
    how="left",
    validate="many_to_one"
)

merged["target_metadata_match"] = (
    merged["target_chembl_id"] ==
    merged["metadata_target_id"]
)

merged["document_metadata_match"] = (
    merged["document_chembl_id"] ==
    merged["metadata_document_id"]
)

merged["eligible_for_validated_benchmark"] = False

merged.to_csv(
    OUT / "chembl_enriched_activity.csv",
    index=False
)

print("\n=== ASSAY CONFIDENCE SUMMARY ===")

print(
    merged["confidence_score"]
    .value_counts(dropna=False)
    .to_string()
)

print("\n=== SOURCE DOCUMENTS ===")

print(pd.DataFrame(documents)[[
    "document_chembl_id",
    "year",
    "title",
    "doi"
]].to_string(index=False))

print("\nAssays retrieved:", len(assays))
print("Documents retrieved:", len(documents))
print("Enriched activity records:", len(merged))

print(
    "Target metadata matches:",
    merged["target_metadata_match"].sum()
)

print(
    "Document metadata matches:",
    merged["document_metadata_match"].sum()
)

print("\nCHEMBL METADATA RETRIEVAL COMPLETE")
