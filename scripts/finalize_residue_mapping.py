from pathlib import Path
import pandas as pd
import json

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
AUDIT = RESULTS / "annotation_audit"

mapping = pd.read_csv(
    RESULTS / "residue_mapping.csv"
)

missing = pd.read_csv(
    AUDIT / "pdbx_unobs_or_zero_occ_residues.csv"
)

corrections = []

for chain in ["A", "B"]:

    audit = pd.read_csv(
        AUDIT / f"PIM2_chain_{chain}_mapping_audit.csv"
    )

    assert audit["residue_identity_agreement"].all()

    differences = audit[
        ~audit["position_agreement"]
    ]

    for _, row in differences.iterrows():

        mask = (
            (mapping["gene"] == "PIM2") &
            (mapping["chain"] == chain) &
            (mapping["structure_position"] ==
             row["structure_position"])
        )

        assert mask.sum() == 1

        old = int(row["canonical_position"])
        new = int(row["deposited_canonical_position"])

        mapping.loc[mask, "canonical_position"] = new
        mapping.loc[mask, "canonical_aa"] = (
            row["deposited_aa"]
        )

        corrections.append({
            "gene": "PIM2",
            "chain": chain,
            "structure_position": int(
                row["structure_position"]
            ),
            "amino_acid": row["structure_aa"],
            "original_position": old,
            "corrected_position": new
        })

        print(f"CORRECTED: Chain {chain}: {old} -> {new}")

mapping["mapping_method"] = mapping["gene"].map({
    "PIM2": "Deposited annotation cross-check",
    "PIM3": "Canonical sequence alignment"
})

for chain in ["A", "B"]:

    subset = mapping[
        (mapping["gene"] == "PIM2") &
        (mapping["chain"] == chain)
    ]

    assert not subset["canonical_position"].duplicated().any()

    observed = set(subset["canonical_position"])
    computed_missing = set(range(1, 312)) - observed

    deposited_missing = set(
        missing.loc[
            (missing["auth_asym_id"] == chain) &
            (missing["polymer_flag"] == "Y") &
            (missing["PDB_model_num"] == 1),
            "auth_seq_id"
        ].astype(int)
    )

    deposited_missing = {
        x for x in deposited_missing
        if 1 <= x <= 311
    }

    assert computed_missing == deposited_missing, (
        f"Mapping disagreement remains in Chain {chain}"
    )

    print(f"\nPIM2 CHAIN {chain}")
    print("Mapped residues:", len(observed))
    print("Missing residues:", len(computed_missing))
    print("Deposited annotation agreement: 100%")

mapping.to_csv(
    RESULTS / "residue_mapping_validated.csv",
    index=False
)

with open(
    AUDIT / "mapping_corrections.json",
    "w", encoding="utf-8"
) as f:
    json.dump(corrections, f, indent=2)

print("\nTotal corrections:", len(corrections))
print("VALIDATED RESIDUE MAPPING PASS")
