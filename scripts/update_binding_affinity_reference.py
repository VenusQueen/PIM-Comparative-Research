from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path.cwd()
DATA = ROOT / "data/curated/pharmacology"
OUT = ROOT / "results/pharmacology"

path = DATA / "assay_reconciliation.csv"

df = pd.read_csv(path)

new = pd.DataFrame([{
    "compound": "AZD1208",
    "source_year": 2014,
    "doi": "10.1182/blood-2013-04-495366",
    "endpoint": "Kd",
    "PIM2_nM": 0.88,
    "PIM3_nM": 0.76,
    "ATP_uM": np.nan,
    "assay_method": "KINOMEscan_competition_binding",
    "source_status": "primary_table_2_verified",
    "comparability_status":
        "same_reported_platform_construct_review_pending",
    "benchmark_eligible": False
}])

df = pd.concat(
    [df, new],
    ignore_index=True
).drop_duplicates(
    subset=[
        "compound",
        "doi",
        "endpoint",
        "PIM2_nM",
        "PIM3_nM",
        "ATP_uM"
    ],
    keep="last"
)

df.to_csv(path, index=False)

df["potency_ratio"] = (
    df["PIM2_nM"] / df["PIM3_nM"]
)

df["log10_ratio"] = np.log10(
    df["potency_ratio"]
)

df["apparent_preference"] = np.select(
    [
        df["potency_ratio"].gt(1),
        df["potency_ratio"].lt(1)
    ],
    ["PIM3", "PIM2"],
    default="equal"
)

df.to_csv(
    OUT / "reconciled_potency_comparisons.csv",
    index=False
)

print(df[[
    "compound",
    "source_year",
    "endpoint",
    "PIM2_nM",
    "PIM3_nM",
    "potency_ratio"
]].round(4).to_string(index=False))

print("\nTotal comparisons:", len(df))
print("BINDING AFFINITY REFERENCE ADDED")
