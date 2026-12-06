from pathlib import Path
from urllib.request import urlopen
from datetime import datetime, timezone
import hashlib
import json
import time
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"
RAW = ROOT / "data/raw/chembl_priority_assays"

RAW.mkdir(parents=True, exist_ok=True)

BASE = "https://www.ebi.ac.uk/chembl/api/data"

df = pd.read_csv(
    OUT / "assay_pair_preliminary_review.csv"
)

priority = df[df["preliminary_status"].isin([
    "promising_pending_review",
    "ATP_conditions_pending"
])].copy()

manifest = []

def retrieve(resource, identifier):

    url = f"{BASE}/{resource}/{identifier}.json"
    path = RAW / f"{resource}_{identifier}.json"

    if path.exists():

        raw = path.read_bytes()
        print("CACHE:", identifier)

    else:

        for attempt in range(1, 6):

            try:

                with urlopen(url, timeout=60) as response:
                    raw = response.read()

                json.loads(raw)

                temp = path.with_suffix(".tmp")
                temp.write_bytes(raw)
                temp.replace(path)

                break

            except Exception as exc:

                print(f"Attempt {attempt}: {exc}")

                if attempt == 5:
                    raise

                time.sleep(5 * 2 ** (attempt - 1))

    manifest.append({
        "resource": resource,
        "identifier": identifier,
        "source_url": url,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "processed_utc": datetime.now(
            timezone.utc
        ).isoformat()
    })

    time.sleep(0.3)

    return json.loads(raw)

records = []

for row in priority.itertuples(index=False):

    doc = retrieve(
        "document",
        row.document_chembl_id
    )

    a = retrieve("assay", row.PIM2_assay_id)
    b = retrieve("assay", row.PIM3_assay_id)

    target_match = (
        a.get("target_chembl_id") == "CHEMBL4523"
        and b.get("target_chembl_id") == "CHEMBL5407"
    )

    document_match = (
        a.get("document_chembl_id")
        == row.document_chembl_id
        and b.get("document_chembl_id")
        == row.document_chembl_id
    )

    records.append({
        "review_group": row.review_group,
        "compound_pairs": row.compound_pairs,
        "document_chembl_id": row.document_chembl_id,
        "title": doc.get("title"),
        "year": doc.get("year"),
        "doi": doc.get("doi"),
        "pubmed_id": doc.get("pubmed_id"),
        "patent_id": doc.get("patent_id"),
        "document_type": doc.get("doc_type"),
        "PIM2_assay": row.PIM2_assay_id,
        "PIM3_assay": row.PIM3_assay_id,
        "PIM2_confidence": a.get("confidence_score"),
        "PIM3_confidence": b.get("confidence_score"),
        "PIM2_description": a.get("description"),
        "PIM3_description": b.get("description"),
        "target_metadata_match": target_match,
        "document_metadata_match": document_match,
        "benchmark_eligible": False
    })

result = pd.DataFrame(records)

result.to_csv(
    OUT / "priority_assay_source_metadata.csv",
    index=False
)

pd.DataFrame(manifest).to_csv(
    OUT / "priority_assay_source_manifest.csv",
    index=False
)

print("\n=== PRIORITY SOURCE DOCUMENTS ===")

for row in result.itertuples(index=False):

    print("\n" + "=" * 65)
    print("Group:", row.review_group)
    print("Compounds:", row.compound_pairs)
    print("Title:", row.title)
    print("Year:", row.year)
    print("DOI:", row.doi)
    print("PMID:", row.pubmed_id)
    print("Patent:", row.patent_id)
    print("Document type:", row.document_type)
    print("Target match:", row.target_metadata_match)
    print("Document match:", row.document_metadata_match)
    print("PIM2 confidence:", row.PIM2_confidence)
    print("PIM3 confidence:", row.PIM3_confidence)

print("\nPriority groups:", len(result))
print("Candidate comparisons:", result["compound_pairs"].sum())

print("\nPRIORITY SOURCE RETRIEVAL COMPLETE")
