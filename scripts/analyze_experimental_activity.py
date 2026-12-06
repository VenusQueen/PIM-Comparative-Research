from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/curated/pharmacology"
OUT = ROOT / "results/pharmacology"
OUT.mkdir(parents=True, exist_ok=True)

UNIT_FACTORS = {
    "pM": 0.001,
    "nM": 1.0,
    "uM": 1000.0,
    "mM": 1000000.0
}

TARGETS = {
    "PIM2": "Q9P1W9",
    "PIM3": "Q86V86"
}

GROUP_KEYS = [
    "compound",
    "endpoint",
    "atp_condition",
    "atp_uM",
    "source_pmid_or_pmc",
    "source_location",
    "evidence_category"
]

def load_activity(filename, category):

    df = pd.read_csv(DATA / filename)

    df["evidence_category"] = category

    assert df["target"].isin(TARGETS).all()
    assert df["unit"].isin(UNIT_FACTORS).all()
    assert df["endpoint"].isin(["Ki", "IC50"]).all()
    assert df["relation"].eq("=").all()

    assert (
        df["target"].map(TARGETS) == df["uniprot"]
    ).all()

    df["value"] = pd.to_numeric(
        df["value"], errors="raise"
    )

    assert np.isfinite(df["value"]).all()
    assert df["value"].gt(0).all()

    assert not df.duplicated(
        GROUP_KEYS + ["target"]
    ).any(), "Duplicate or ambiguous activity records"

    df["value_nM"] = (
        df["value"] *
        df["unit"].map(UNIT_FACTORS)
    )

    return df

primary = load_activity(
    "experimental_activity.csv",
    "primary_source"
)

candidate = load_activity(
    "candidate_activity.csv",
    "provisional"
)

df = pd.concat(
    [primary, candidate],
    ignore_index=True
)

df.to_csv(
    OUT / "normalized_activity.csv",
    index=False
)

records = []

for keys, group in df.groupby(
    GROUP_KEYS, dropna=False
):

    if set(group["target"]) != {"PIM2", "PIM3"}:
        print("INCOMPLETE TARGET PAIR:", keys)
        continue

    assert len(group) == 2

    p2 = group[group["target"] == "PIM2"].iloc[0]
    p3 = group[group["target"] == "PIM3"].iloc[0]

    ratio = p2["value_nM"] / p3["value_nM"]

    same_assay_label = (
        p2["assay_type"] == p3["assay_type"]
    )

    if p2["evidence_category"] == "provisional":
        status = "primary_verification_pending"

    elif not same_assay_label:
        status = "cross_assay_descriptive_only"

    else:
        status = "assay_metadata_review_pending"

    records.append({
        "compound": p2["compound"],
        "endpoint": p2["endpoint"],
        "atp_condition": p2["atp_condition"],
        "atp_uM": p2["atp_uM"],
        "PIM2_nM": p2["value_nM"],
        "PIM3_nM": p3["value_nM"],
        "PIM2_PIM3_ratio": ratio,
        "log10_ratio": np.log10(ratio),
        "lower_reported_value": (
            "PIM3" if ratio > 1
            else "PIM2" if ratio < 1
            else "equal"
        ),
        "same_assay_label": same_assay_label,
        "evidence_category": p2["evidence_category"],
        "source": p2["source_pmid_or_pmc"],
        "benchmark_status": status,
        "eligible_for_validated_benchmark": False
    })

result = pd.DataFrame(records)

result.to_csv(
    OUT / "experimental_potency_ratios.csv",
    index=False
)

print("\n=== EXPERIMENTAL POTENCY COMPARISON ===")

print(result[[
    "compound",
    "endpoint",
    "atp_condition",
    "PIM2_nM",
    "PIM3_nM",
    "PIM2_PIM3_ratio",
    "benchmark_status"
]].round(4).to_string(index=False))

print("\nPrimary-source records:", len(primary))
print("Provisional records:", len(candidate))
print("Total activity records:", len(df))
print("Paired comparisons:", len(result))

print(
    "Validated benchmark pairs:",
    result["eligible_for_validated_benchmark"].sum()
)

print("\nPHARMACOLOGICAL VALIDATION COMPLETE")
