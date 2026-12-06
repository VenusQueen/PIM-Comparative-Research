from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/pharmacology"

df = pd.read_csv(
    OUT / "assay_pair_review_inventory.csv"
)

reviews = {
    "AP001": (
        192,
        "ATP_conditions_pending",
        "Shared AlphaScreen protocol; exact ATP concentrations missing"
    ),
    "AP002": (
        178,
        "promising_pending_review",
        "Shared HTRF protocol; description truncated"
    ),
    "AP003": (
        135,
        "insufficient_metadata",
        "ATP depletion assay; detailed conditions missing"
    ),
    "AP004": (
        54,
        "condition_mismatch",
        "ATP 4 versus 40 uM; BAD 10 versus 100 uM; PIM1 label inconsistency"
    ),
    "AP005": (
        46,
        "promising_pending_review",
        "Shared substrate and detection; ATP and construct boundaries pending"
    ),
    "AP006": (
        31,
        "insufficient_metadata",
        "Enzyme origin and assay conditions unknown"
    ),
    "AP007": (
        27,
        "promising_pending_review",
        "Shared PIM tide substrate and incubation; ATP pending"
    ),
    "AP008": (
        18,
        "insufficient_metadata",
        "Full length recombinant proteins; detailed conditions missing"
    ),
    "AP009": (
        17,
        "promising_pending_review",
        "Shared TR-FRET method; ATP and constructs pending"
    ),
    "AP010": (
        16,
        "condition_mismatch",
        "ATP 4 versus 40 uM; BAD 10 versus 100 uM; PIM1 label inconsistency"
    )
}

df["preliminary_status"] = "not_yet_reviewed"
df["review_rationale"] = ""
df["benchmark_eligible"] = False

for group, (count, status, reason) in reviews.items():

    mask = df["review_group"].eq(group)

    assert mask.sum() == 1
    assert df.loc[mask, "compound_pairs"].iloc[0] == count

    df.loc[mask, "preliminary_status"] = status
    df.loc[mask, "review_rationale"] = reason

df.to_csv(
    OUT / "assay_pair_preliminary_review.csv",
    index=False
)

summary = df.groupby("preliminary_status").agg(
    assay_groups=("review_group", "count"),
    compound_pairs=("compound_pairs", "sum")
)

print("\n=== PRELIMINARY ASSAY REVIEW ===")
print(summary.to_string())

print("\nTotal assay groups:", len(df))
print("Total comparisons:", df["compound_pairs"].sum())
print("Validated benchmarks:", df["benchmark_eligible"].sum())

print("\nASSAY TRIAGE COMPLETE")
