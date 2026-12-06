from pathlib import Path
from urllib.request import urlopen
from urllib.parse import urlencode, urljoin
from datetime import datetime, timezone
import hashlib
import json
import time
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/chembl_expanded"
OUT = ROOT / "results/pharmacology"

RAW.mkdir(parents=True, exist_ok=True)

BASE = "https://www.ebi.ac.uk/chembl/api/data"

TARGETS = {
    "PIM2": "CHEMBL4523",
    "PIM3": "CHEMBL5407"
}

inventory = []
manifest = []

for target, identifier in TARGETS.items():

    print(f"\n=== RETRIEVING {target} ===")

    query = urlencode({
        "target_chembl_id": identifier,
        "standard_type": "IC50",
        "standard_units": "nM",
        "standard_relation": "=",
        "assay_type": "B",
        "limit": 1000
    })

    url = f"{BASE}/activity.json?{query}"

    page = 0
    count = 0

    while url:

        page += 1

        filename = f"{target}_page_{page:03d}.json"
        cache = RAW / filename

        if cache.exists():

            raw = cache.read_bytes()
            payload = json.loads(raw)

            if "activities" not in payload:
                raise ValueError(f"Invalid cache: {filename}")

            print(f"Reusing saved page: {filename}")

        else:

            for attempt in range(1, 6):

                try:

                    with urlopen(url, timeout=90) as response:
                        raw = response.read()

                    payload = json.loads(raw)

                    if "activities" not in payload:
                        raise ValueError("Invalid API response")

                    temp = cache.with_suffix(".tmp")
                    temp.write_bytes(raw)
                    temp.replace(cache)

                    break

                except Exception as exc:

                    print(
                        f"Attempt {attempt}/5 failed: {exc}",
                        flush=True
                    )

                    if attempt == 5:
                        raise

                    delay = 5 * (2 ** (attempt - 1))

                    print(
                        f"Retrying in {delay} seconds",
                        flush=True
                    )

                    time.sleep(delay)

        manifest.append({
            "target": target,
            "filename": filename,
            "url": url,
            "sha256": hashlib.sha256(raw).hexdigest(),
            "retrieved_utc": datetime.now(
                timezone.utc
            ).isoformat()
        })

        records = payload["activities"]

        for record in records:
            record["target"] = target
            inventory.append(record)

        count += len(records)

        print(
            f"Page {page} | "
            f"Retrieved {count} records"
        )

        next_page = payload.get(
            "page_meta", {}
        ).get("next")

        url = (
            urljoin(BASE + "/", next_page)
            if next_page else None
        )

        time.sleep(0.5)

df = pd.DataFrame(inventory)

assert not df.empty

df.to_csv(
    OUT / "expanded_chembl_activity_inventory.csv",
    index=False
)

pd.DataFrame(manifest).to_csv(
    OUT / "expanded_chembl_manifest.csv",
    index=False
)

pim2 = set(
    df.loc[
        df["target"].eq("PIM2"),
        "molecule_chembl_id"
    ].dropna()
)

pim3 = set(
    df.loc[
        df["target"].eq("PIM3"),
        "molecule_chembl_id"
    ].dropna()
)

shared = sorted(pim2 & pim3)

pd.DataFrame({
    "molecule_chembl_id": shared,
    "review_status": "assay_review_pending"
}).to_csv(
    OUT / "shared_inhibitor_candidates.csv",
    index=False
)

print("\n=== EXPANDED LIBRARY SUMMARY ===")
print("Total activity records:", len(df))
print("Unique PIM2 compounds:", len(pim2))
print("Unique PIM3 compounds:", len(pim3))
print("Shared compounds:", len(shared))

print("\nEXPANDED INHIBITOR RETRIEVAL COMPLETE")
