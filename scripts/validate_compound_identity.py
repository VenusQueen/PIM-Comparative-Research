from pathlib import Path
from urllib.request import urlopen
from urllib.parse import urlencode
import hashlib
import json
import time
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/curated/pharmacology"
RAW = ROOT / "data/raw/compounds"

df = pd.read_csv(DATA / "compound_properties.csv")

BASE = "https://www.ebi.ac.uk/chembl/api/data"

records = []

for row in df.itertuples(index=False):

    print(f"\nValidating {row.compound}")

    query = urlencode({
        "molecule_structures__standard_inchi_key":
            row.InChIKey,
        "limit": 100
    })

    url = f"{BASE}/molecule.json?{query}"

    record = {
        "compound": row.compound,
        "pubchem_cid": row.CID,
        "pubchem_inchikey": row.InChIKey,
        "chembl_ids": "",
        "exact_matches": 0,
        "source_url": url,
        "source_sha256": "",
        "identity_status": "pending"
    }

    try:
        with urlopen(url, timeout=45) as response:
            raw = response.read()

        payload = json.loads(raw)

        (RAW / f"{row.compound}_chembl.json").write_bytes(raw)

        record["source_sha256"] = (
            hashlib.sha256(raw).hexdigest()
        )

        matches = []

        for molecule in payload.get("molecules", []):

            structure = (
                molecule.get("molecule_structures") or {}
            )

            if (
                structure.get("standard_inchi_key")
                == row.InChIKey
            ):
                matches.append(
                    molecule["molecule_chembl_id"]
                )

        record["chembl_ids"] = ";".join(matches)
        record["exact_matches"] = len(matches)

        if len(matches) == 1:
            record["identity_status"] = (
                "exact_cross_database_structure_match"
            )
        elif len(matches) > 1:
            record["identity_status"] = (
                "multiple_exact_records_review_pending"
            )
        else:
            record["identity_status"] = (
                "no_exact_match_manual_review_required"
            )

    except Exception as exc:
        record["identity_status"] = "retrieval_error"
        record["error"] = str(exc)

    records.append(record)

    print("PubChem CID:", row.CID)
    print("ChEMBL IDs:", record["chembl_ids"])
    print("Status:", record["identity_status"])

    time.sleep(0.5)

result = pd.DataFrame(records)

result.to_csv(
    DATA / "compound_identity_validation.csv",
    index=False
)

print("\n=== CHEMICAL IDENTITY VALIDATION ===")

print(result[[
    "compound",
    "pubchem_cid",
    "chembl_ids",
    "identity_status"
]].to_string(index=False))

print("\nCompounds assessed:", len(result))

print(
    "Exact unique matches:",
    result["identity_status"].eq(
        "exact_cross_database_structure_match"
    ).sum()
)

print("\nIDENTITY CROSSCHECK COMPLETE")
