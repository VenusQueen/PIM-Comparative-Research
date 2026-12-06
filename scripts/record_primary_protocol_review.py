from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"

df = pd.read_csv(
    OUT / "complete_assay_evidence_inventory.csv"
)

df["primary_source_url"] = ""
df["primary_source_inspected"] = False
df["protocol_review_status"] = "pending"
df["primary_review_notes"] = ""
df["PIM2_incubation_min"] = pd.NA
df["PIM3_incubation_min"] = pd.NA
df["PIM2_ATP_uM"] = pd.NA
df["PIM3_ATP_uM"] = pd.NA
df["PIM2_substrate_uM"] = pd.NA
df["PIM3_substrate_uM"] = pd.NA

for i, row in df.iterrows():

    if pd.notna(row["doi"]):

        df.loc[i, "primary_source_url"] = (
            "https://doi.org/" + str(row["doi"])
        )

    elif pd.notna(row["patent_id"]):

        patent = str(
            row["patent_id"]
        ).replace("-", "")

        df.loc[i, "primary_source_url"] = (
            "https://patents.google.com/patent/"
            + patent + "/en"
        )

# AP001: partial original-source evidence

mask = df["review_group"].eq("AP001")

df.loc[mask, "protocol_review_status"] = (
    "primary_protocol_partial_review"
)

df.loc[mask, "primary_review_notes"] = (
    "High ATP AlphaScreen assay; "
    "kinase-specific ATP and Km values "
    "require full-text verification."
)

# AP002: original protocol inspected

mask = df["review_group"].eq("AP002")

df.loc[mask, "primary_source_inspected"] = True

df.loc[mask, "protocol_review_status"] = (
    "confirmed_protocol_difference"
)

df.loc[mask, "PIM2_incubation_min"] = 45
df.loc[mask, "PIM3_incubation_min"] = 90

df.loc[mask, "primary_review_notes"] = (
    "US9321756B2, Biological Activity, "
    "Pim Enzyme Assays: different incubation "
    "times and protein sourcing. "
    "ATP concentrations unresolved."
)

# Previously identified database-description differences

for group in ["AP004", "AP010"]:

    mask = df["review_group"].eq(group)

    df.loc[mask, "protocol_review_status"] = (
        "database_reported_condition_difference"
    )

    df.loc[mask, "PIM2_ATP_uM"] = 4
    df.loc[mask, "PIM3_ATP_uM"] = 40

    df.loc[mask, "PIM2_substrate_uM"] = 10
    df.loc[mask, "PIM3_substrate_uM"] = 100

    df.loc[mask, "primary_review_notes"] = (
        "Different ATP and substrate concentrations "
        "in ChEMBL assay descriptions; "
        "original source and PIM1 label "
        "inconsistency require verification."
    )

df["benchmark_eligible"] = False

df.to_csv(
    OUT / "primary_protocol_review_inventory.csv",
    index=False
)

summary = df.groupby(
    "protocol_review_status"
).agg(
    assay_groups=("review_group", "count"),
    compound_pairs=("compound_pairs", "sum")
)

assert summary["compound_pairs"].sum() == 881

print("\n=== PRIMARY PROTOCOL REVIEW ===")

print(summary.to_string())

print("\n=== REVIEWED ASSAY GROUPS ===")

print(df.loc[
    df["protocol_review_status"].ne("pending"),
    [
        "review_group",
        "compound_pairs",
        "protocol_review_status"
    ]
].to_string(index=False))

print("\nValidated benchmark pairs: 0")

print("\nPRIMARY PROTOCOL REVIEW SAVED")
