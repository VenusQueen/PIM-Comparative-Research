from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"

df = pd.read_csv(
    OUT / "expanded_activity_review_queue.csv",
    low_memory=False
)

records = []
ambiguous = []

keys = [
    "molecule_chembl_id",
    "document_chembl_id"
]

for identifiers, group in df.groupby(keys):

    molecule, document = identifiers

    p2 = group[group["target"].eq("PIM2")]
    p3 = group[group["target"].eq("PIM3")]

    if p2.empty or p3.empty:
        continue

    if len(p2) != 1 or len(p3) != 1:

        ambiguous.append({
            "molecule_chembl_id": molecule,
            "document_chembl_id": document,
            "PIM2_records": len(p2),
            "PIM3_records": len(p3),
            "review_status":
                "multiple_measurements_require_review"
        })

        continue

    a = p2.iloc[0]
    b = p3.iloc[0]

    ratio = a["value_nM"] / b["value_nM"]

    records.append({
        "molecule_chembl_id": molecule,
        "document_chembl_id": document,
        "PIM2_activity_id": a["activity_id"],
        "PIM3_activity_id": b["activity_id"],
        "PIM2_assay_id": a["assay_chembl_id"],
        "PIM3_assay_id": b["assay_chembl_id"],
        "PIM2_IC50_nM": a["value_nM"],
        "PIM3_IC50_nM": b["value_nM"],
        "PIM2_PIM3_ratio": ratio,
        "log10_ratio": np.log10(ratio),
        "PIM2_assay_description":
            a.get("assay_description"),
        "PIM3_assay_description":
            b.get("assay_description"),
        "review_status":
            "same_document_assay_review_pending",
        "benchmark_eligible": False
    })

pairs = pd.DataFrame(records)
multiple = pd.DataFrame(ambiguous)

pairs.to_csv(
    OUT / "same_document_activity_pairs.csv",
    index=False
)

multiple.to_csv(
    OUT / "ambiguous_document_activity_groups.csv",
    index=False
)

print("\n=== SAME-DOCUMENT PAIRING ===")

print("QC-passed activity records:", len(df))
print("Unambiguous document-level pairs:", len(pairs))
print("Ambiguous measurement groups:", len(multiple))

if not pairs.empty:

    print(
        "Unique paired compounds:",
        pairs["molecule_chembl_id"].nunique()
    )

    print(
        "Source documents:",
        pairs["document_chembl_id"].nunique()
    )

    assays = set(pairs["PIM2_assay_id"]) | set(
        pairs["PIM3_assay_id"]
    )

    print("Unique assays requiring review:", len(assays))

    print("\n=== EXPLORATORY RATIO DISTRIBUTION ===")

    print(
        pairs["PIM2_PIM3_ratio"]
        .describe()
        .round(4)
        .to_string()
    )

    print("\n=== EXPLORATORY POTENCY GROUPS ===")

    print(
        "At least 10-fold lower PIM3 IC50:",
        pairs["PIM2_PIM3_ratio"].ge(10).sum()
    )

    print(
        "At least 10-fold lower PIM2 IC50:",
        pairs["PIM2_PIM3_ratio"].le(0.1).sum()
    )

    print(
        "Within two-fold:",
        pairs["PIM2_PIM3_ratio"]
        .between(0.5, 2).sum()
    )

print("\nValidated benchmark pairs: 0")

print("\nSAME-DOCUMENT PAIRING COMPLETE")
