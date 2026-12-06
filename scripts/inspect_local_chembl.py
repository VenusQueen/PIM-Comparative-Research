from pathlib import Path
import sqlite3
import pandas as pd

DB = (
    Path.home()
    / "ResearchDatabases"
    / "ChEMBL"
    / "chembl_36"
    / "chembl_36"
    / "chembl_36_sqlite"
    / "chembl_36.db"
)

assert DB.is_file(), "Database file missing"

print("\n=== LOCAL CHEMBL DATABASE ===")

print("Database:", DB)
print("Size GB:", round(DB.stat().st_size / 1024**3, 3))

conn = sqlite3.connect(
    DB.as_uri() + "?mode=ro",
    uri=True
)

conn.execute("PRAGMA query_only = ON")

print("SQLite connection: PASS")
print("Read-only mode: ENABLED")

tables = pd.read_sql_query(
    """
    SELECT name
    FROM sqlite_master
    WHERE type = 'table'
    ORDER BY name
    """,
    conn
)

print("\n=== DATABASE SCHEMA ===")

print("Total tables:", len(tables))

required = [
    "docs",
    "assays",
    "activities",
    "molecule_dictionary",
    "compound_structures",
    "target_dictionary",
    "version"
]

for table in required:

    exists = table in set(tables["name"])

    print(
        table,
        "PASS" if exists else "MISSING"
    )

assert set(required).issubset(
    set(tables["name"])
)

print("\n=== DATABASE VERSION ===")

print(
    pd.read_sql_query(
        "SELECT * FROM version",
        conn
    ).to_string(index=False)
)

print("\n=== DOCUMENT TABLE COLUMNS ===")

print(
    pd.read_sql_query(
        "PRAGMA table_info(docs)",
        conn
    )[["name", "type"]].to_string(index=False)
)

print("\n=== PRIORITY SOURCE RECOVERY ===")

documents = [
    "CHEMBL3639088",
    "CHEMBL3886684",
    "CHEMBL2034948",
    "CHEMBL4340512",
    "CHEMBL4043238"
]

placeholders = ",".join(
    ["?"] * len(documents)
)

result = pd.read_sql_query(
    f"""
    SELECT *
    FROM docs
    WHERE chembl_id IN ({placeholders})
    """,
    conn,
    params=documents
)

fields = [
    "chembl_id",
    "title",
    "year",
    "journal",
    "doi",
    "pubmed_id",
    "patent_id",
    "doc_type"
]

for row in result.to_dict("records"):

    print("\n" + "=" * 60)

    for field in fields:

        if field in row:
            print(f"{field}: {row[field]}")

print("\nRequired documents:", len(documents))
print("Recovered documents:", len(result))

missing = set(documents) - set(
    result["chembl_id"]
)

print("Missing documents:", sorted(missing))

out = Path("results/pharmacology")
out.mkdir(parents=True, exist_ok=True)

result.to_csv(
    out / "local_chembl_priority_documents.csv",
    index=False
)

conn.close()

print("\nLOCAL DATABASE INSPECTION COMPLETE")
