from pathlib import Path
from urllib.request import urlopen
from urllib.parse import quote
from datetime import datetime, timezone
import hashlib
import json
import time
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/compounds"
OUT = ROOT / "data/curated/pharmacology"

RAW.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

compounds = [
    "AZD1208",
    "PIM447",
    "INCB053914"
]

properties = [
    "MolecularFormula",
    "MolecularWeight",
    "SMILES",
    "ConnectivitySMILES",
    "InChI",
    "InChIKey",
    "IUPACName",
    "XLogP",
    "TPSA",
    "HBondDonorCount",
    "HBondAcceptorCount",
    "RotatableBondCount",
    "HeavyAtomCount"
]

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"

records = []
failures = []

for name in compounds:

    print(f"\nRetrieving {name}")

    url = (
        f"{BASE}/compound/name/{quote(name)}"
        f"/property/{','.join(properties)}/JSON"
    )

    try:
        with urlopen(url, timeout=45) as response:
            raw = response.read()

        payload = json.loads(raw)

        entries = payload["PropertyTable"]["Properties"]

        if len(entries) != 1:
            raise ValueError("Ambiguous compound identity")

        entry = entries[0]

        raw_file = RAW / f"{name}_pubchem.json"
        raw_file.write_bytes(raw)

        for key in ["CID", "InChIKey", "SMILES"]:
            if not entry.get(key):
                raise ValueError(f"Missing required field: {key}")

        entry["compound"] = name
        entry["source_url"] = url
        entry["retrieved_utc"] = (
            datetime.now(timezone.utc).isoformat()
        )

        entry["source_sha256"] = (
            hashlib.sha256(raw).hexdigest()
        )

        entry["identity_status"] = (
            "pubchem_retrieved_crosscheck_pending"
        )

        records.append(entry)

        print("CID:", entry["CID"])
        print("Formula:", entry["MolecularFormula"])
        print("Molecular weight:", entry["MolecularWeight"])
        print("InChIKey:", entry["InChIKey"])
        print("RETRIEVAL PASS")

    except Exception as exc:
        failures.append(name)
        print(f"RETRIEVAL FAILED | {name}: {exc}")

    time.sleep(0.5)

if records:
    df = pd.DataFrame(records)

    df.to_csv(
        OUT / "compound_properties.csv",
        index=False
    )

    print("\n=== COMPOUND SUMMARY ===")

    print(df[[
        "compound",
        "CID",
        "MolecularFormula",
        "MolecularWeight",
        "XLogP",
        "TPSA"
    ]].to_string(index=False))

print("\nCompounds retrieved:", len(records))
print("Failed retrievals:", len(failures))

if failures:
    print("FAILED:", ", ".join(failures))
    raise SystemExit(1)

print("\nCHEMICAL STRUCTURE RETRIEVAL COMPLETE")
