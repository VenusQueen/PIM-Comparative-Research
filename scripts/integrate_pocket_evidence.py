from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "binding_pocket"

pocket = pd.read_csv(
    OUT / "extended_pocket_comparison.csv"
)

tables = []

for chain in ["A", "B"]:

    dev = pd.read_csv(
        RESULTS / "structural_superposition"
        / f"chain_{chain}_plddt_0_deviations.csv"
    )

    dev["PIM2_chain"] = chain
    tables.append(dev)

deviations = pd.concat(
    tables, ignore_index=True
)

combined = pocket.merge(
    deviations[[
        "PIM2_chain",
        "PIM2_position",
        "PIM3_position",
        "CA_distance_A"
    ]],
    on=[
        "PIM2_chain",
        "PIM2_position",
        "PIM3_position"
    ],
    how="left",
    validate="one_to_one"
)

combined["low_confidence_flag"] = (
    combined["PIM3_pLDDT"] < 90
)

combined["missing_atom_flag"] = (
    combined["missing_atom_records"] > 0
)

combined["large_CA_deviation_flag"] = (
    combined["CA_distance_A"] >= 2
)

combined.to_csv(
    OUT / "integrated_pocket_evidence.csv",
    index=False
)

candidates = combined[
    combined["identical"].eq(False)
].copy()

candidates.to_csv(
    OUT / "nonconserved_pocket_candidates.csv",
    index=False
)

print("\n=== INTEGRATED POCKET EVIDENCE ===")

for chain in ["A", "B"]:

    df = combined[
        combined["PIM2_chain"] == chain
    ]

    first = df[df["shell"] == "First shell"]

    print(f"\nCHAIN {chain}")
    print("First-shell residues:", len(first))
    print("Mean contact-residue CA deviation:",
          round(first["CA_distance_A"].mean(), 4))
    print("Maximum contact-residue CA deviation:",
          round(first["CA_distance_A"].max(), 4))
    print("Minimum pocket pLDDT:",
          first["PIM3_pLDDT"].min())
    print("Missing CA comparisons:",
          first["CA_distance_A"].isna().sum())

print("\n=== NONCONSERVED CANDIDATES ===")

print(candidates[[
    "PIM2_chain",
    "PIM2_position",
    "PIM2_aa",
    "PIM3_position",
    "PIM3_aa",
    "distance_A",
    "CA_distance_A",
    "PIM3_pLDDT",
    "missing_atom_records"
]].round(3).to_string(index=False))

print("\nINTEGRATED POCKET ANALYSIS COMPLETE")
