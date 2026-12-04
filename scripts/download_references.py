from pathlib import Path
from urllib.request import urlopen
import csv
import hashlib

ROOT = Path(__file__).resolve().parents[1]

MANIFESTS = [
    ROOT / "docs" / "sequence_provenance.csv",
    ROOT / "docs" / "structure_provenance.csv",
]

def sha256(data):
    return hashlib.sha256(data).hexdigest().upper()

for manifest in MANIFESTS:
    with manifest.open(encoding="utf-8-sig", newline="") as f:
        records = list(csv.DictReader(f))

    for record in records:
        url = record.get("SourceURL") or record["Source"]
        path = ROOT / record["File"]
        expected = record["SHA256"].upper()

        path.parent.mkdir(parents=True, exist_ok=True)

        if path.exists():
            actual = sha256(path.read_bytes())
            if actual == expected:
                print(f"PASS | Existing | {path.name}")
                continue
            raise RuntimeError(
                f"Existing file checksum mismatch: {path.name}"
            )

        print(f"Downloading: {url}")

        with urlopen(url, timeout=120) as response:
            content = response.read()

        actual = sha256(content)

        if actual != expected:
            raise RuntimeError(
                f"Checksum mismatch: {path.name}\n"
                f"Expected: {expected}\n"
                f"Received: {actual}"
            )

        path.write_bytes(content)
        print(f"PASS | Downloaded | {path.name}")

print("\nREFERENCE INTEGRITY VALIDATION PASS")
