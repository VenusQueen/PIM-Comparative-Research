from pathlib import Path
import hashlib
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"

source = (
    ROOT / "data/raw/primary_sources"
    / "US8987457B2.pdf"
)

assert source.is_file()

sha256 = hashlib.sha256(
    source.read_bytes()
).hexdigest()

conditions = pd.DataFrame([
    {
        "target": "PIM1",
        "enzyme_source": "INV",
        "enzyme_nM": 0.0025,
        "ATP_uM": 2800,
        "ATP_Km_apparent_uM": 246
    },
    {
        "target": "PIM2",
        "enzyme_source": "INV",
        "enzyme_nM": 0.01,
        "ATP_uM": 500,
        "ATP_Km_apparent_uM": 4
    },
    {
        "target": "PIM3",
        "enzyme_source": "NVS",
        "enzyme_nM": 0.005,
        "ATP_uM": 2500,
        "ATP_Km_apparent_uM": 50
    }
])

conditions["BAD_peptide_nM"] = 50
conditions["reaction_min_approx"] = 120
conditions["DMSO_percent"] = 2.5
conditions["assay_method"] = "AlphaScreen"

conditions["ATP_over_Km"] = (
    conditions["ATP_uM"]
    / conditions["ATP_Km_apparent_uM"]
)

conditions["hypothetical_correction_factor"] = (
    1 + conditions["ATP_over_Km"]
)

conditions["source_patent"] = "US8987457B2"
conditions["source_pdf_page"] = 136
conditions["source_patent_column"] = 267
conditions["source_sha256"] = sha256

conditions.to_csv(
    OUT / "AP001_verified_assay_conditions.csv",
    index=False
)

review = pd.read_csv(
    OUT / "primary_protocol_review_inventory.csv"
)

mask = review["review_group"].eq("AP001")

assert mask.sum() == 1
assert review.loc[mask, "compound_pairs"].iloc[0] == 192

review.loc[mask, "primary_source_inspected"] = True

review.loc[mask, "protocol_review_status"] = (
    "confirmed_protocol_difference"
)

review.loc[mask, "PIM2_ATP_uM"] = 500
review.loc[mask, "PIM3_ATP_uM"] = 2500

review.loc[mask, "PIM2_substrate_uM"] = 0.05
review.loc[mask, "PIM3_substrate_uM"] = 0.05

review.loc[mask, "PIM2_incubation_min"] = 120
review.loc[mask, "PIM3_incubation_min"] = 120

review.loc[mask, "primary_review_notes"] = (
    "US8987457B2, PDF page 136, column 267. "
    "ATP 500 vs 2500 uM; apparent ATP Km 4 vs 50 uM; "
    "ATP/Km 125 vs 50; enzyme concentration "
    "0.01 vs 0.005 nM; enzyme sources INV vs NVS. "
    "Table 4 on PDF pages 136-138. "
    "Compound-level table reconciliation pending. "
    "Not a strict matched-condition benchmark."
)

review.loc[mask, "benchmark_eligible"] = False

review.to_csv(
    OUT / "primary_protocol_review_inventory.csv",
    index=False
)

pairs = pd.read_csv(
    OUT / "reconciled_activity_pairs.csv"
)

ap = pairs[
    pairs["document_chembl_id"].eq("CHEMBL3639088")
    & pairs["PIM2_assay_id"].eq("CHEMBL3707802")
    & pairs["PIM3_assay_id"].eq("CHEMBL3707725")
].copy()

assert len(ap) == 192
assert ap["both_activities_reconciled"].all()

ap["PIM2_hypothetical_Ki_nM"] = (
    ap["PIM2_IC50_nM"] / 126
)

ap["PIM3_hypothetical_Ki_nM"] = (
    ap["PIM3_IC50_nM"] / 51
)

ap["hypothetical_Ki_ratio"] = (
    ap["PIM2_hypothetical_Ki_nM"]
    / ap["PIM3_hypothetical_Ki_nM"]
)

ap["hypothetical_log10_ratio"] = np.log10(
    ap["hypothetical_Ki_ratio"]
)

ap["direction_reversal"] = (
    np.sign(np.log10(ap["PIM2_PIM3_ratio"]))
    != np.sign(ap["hypothetical_log10_ratio"])
)

ap["normalization_status"] = (
    "hypothetical_competitive_inhibition_model"
)

ap["experimentally_measured_Ki"] = False
ap["benchmark_eligible"] = False

ap.to_csv(
    OUT / "AP001_ATP_sensitivity_analysis.csv",
    index=False
)

print("\n=== VERIFIED AP001 CONDITIONS ===")

print(conditions[[
    "target",
    "enzyme_nM",
    "ATP_uM",
    "ATP_Km_apparent_uM",
    "ATP_over_Km",
    "hypothetical_correction_factor"
]].round(4).to_string(index=False))

print("\n=== ATP SENSITIVITY ANALYSIS ===")

print("Compound comparisons:", len(ap))

print("Observed median IC50 ratio:",
      round(ap["PIM2_PIM3_ratio"].median(), 4))

print("Hypothetical median Ki ratio:",
      round(ap["hypothetical_Ki_ratio"].median(), 4))

print("Direction changes:",
      ap["direction_reversal"].sum())

print("Observed PIM3 preference:",
      ap["PIM2_PIM3_ratio"].gt(1).sum())

print("Hypothetical PIM3 preference:",
      ap["hypothetical_Ki_ratio"].gt(1).sum())

print("Observed >=10-fold PIM3 preference:",
      ap["PIM2_PIM3_ratio"].ge(10).sum())

print("Hypothetical >=10-fold PIM3 preference:",
      ap["hypothetical_Ki_ratio"].ge(10).sum())

print("\nSource SHA256:", sha256)

print("\n=== UPDATED PROTOCOL REVIEW ===")

print(
    review.groupby("protocol_review_status")[
        "compound_pairs"
    ].sum().to_string()
)

print("\nValidated benchmark pairs: 0")

print("\nAP001 PRIMARY SOURCE ANALYSIS COMPLETE")
