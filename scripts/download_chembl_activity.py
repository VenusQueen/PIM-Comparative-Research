from pathlib import Path
from urllib.request import urlopen
from urllib.parse import urlencode, urljoin
from datetime import datetime, timezone
import hashlib
import json
import time
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/curated/pharmacology"
RAW = ROOT / "data/raw/chembl_activity"

RAW.mkdir(parents=True, exist_ok=True)

BASE = "https://www.ebi.ac.uk/chembl/api/data"

TARGETS = {
    "PIM2": "Q9P1W9",
    "PIM3": "Q86V86"
}

compounds = pd.read_csv(
    DATA / "compound_identity_validation.csv"
)

assert compounds["identity_status"].eq(
    "exact_cross_database_structure_match"
).all()

manifest = []

def retrieve(resource, params, key):

    url = (
        f"{BASE}/{resource}.json?"
        + urlencode(params)
    )

    rows = []
    page = 0

    while url:

        page += 1

        with urlopen(url, timeout=60) as response:
            raw = response.read()

        payload = json.loads(raw)

        filename = f"{key}_page_{page:03d}.json"

        (RAW / filename).write_bytes(raw)

        manifest.append({
            "file": filename,
            "url": url,
            "sha256": hashlib.sha256(raw).hexdigest(),
            "retrieved_utc": datetime.now(
                timezone.utc
            ).isoformat()
        })

        rows.extend(
            payload.get(
                {"target": "targets", "activity": "activities"}[resource],
                []
            )
        )

        next_page = (
            payload.get("page_meta", {})
            .get("next")
        )

        url = (
            urljoin(BASE + "/", next_page)
            if next_page else None
        )

        time.sleep(0.3)

    return rows

target_ids = {}

for name, accession in TARGETS.items():

    records = retrieve(
        "target",
        {
            "target_components__accession": accession,
            "target_type": "SINGLE PROTEIN",
            "organism": "Homo sapiens",
            "limit": 100
        },
        f"{name}_target"
    )

    matches = [
        r for r in records
        if r.get("target_type") == "SINGLE PROTEIN"
        and r.get("organism") == "Homo sapiens"
        and {
            c.get("accession")
            for c in r.get("target_components", [])
        } == {accession}
    ]

    assert len(matches) == 1, (
        f"Ambiguous target: {name}"
    )

    target_ids[name] = (
        matches[0]["target_chembl_id"]
    )

    print(
        "TARGET VERIFIED:",
        name,
        accession,
        target_ids[name]
    )

all_records = []

for compound in compounds.itertuples(index=False):

    for target, target_id in target_ids.items():

        print(
            f"\nRetrieving {compound.compound} / {target}"
        )

        records = retrieve(
            "activity",
            {
                "molecule_chembl_id":
                    compound.chembl_ids,
                "target_chembl_id": target_id,
                "standard_type__in": "Ki,IC50,Kd",
                "limit": 100
            },
            f"{compound.compound}_{target}_activity"
        )

        for record in records:

            record["compound"] = compound.compound
            record["target"] = target
            record["uniprot"] = TARGETS[target]

            record["review_status"] = (
                "database_record_review_pending"
            )

            all_records.append(record)

        print("Records retrieved:", len(records))

df = pd.DataFrame(all_records)

if not df.empty:

    df.to_csv(
        DATA / "chembl_activity_raw_inventory.csv",
        index=False
    )

    print("\n=== ACTIVITY INVENTORY ===")

    print(
        df.groupby([
            "compound",
            "target",
            "standard_type"
        ]).size().to_string()
    )

pd.DataFrame(manifest).to_csv(
    DATA / "chembl_retrieval_manifest.csv",
    index=False
)

print("\nTotal ChEMBL activity records:", len(df))

print("\nCHEMBL ACTIVITY RETRIEVAL COMPLETE")
