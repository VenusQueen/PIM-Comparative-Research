from pathlib import Path
import pandas as pd
import json

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
AUDIT = RESULTS / "annotation_audit"

missing = pd.read_csv(
    AUDIT / "pdbx_unobs_or_zero_occ_residues.csv"
)

atoms = pd.read_csv(
    AUDIT / "pdbx_unobs_or_zero_occ_atoms.csv"
)

with open(
    RESULTS / "sequence_structure_qc.json",
    encoding="utf-8"
) as f:
    previous = json.load(f)

missing = missing[
    (missing["polymer_flag"] == "Y") &
    (missing["PDB_model_num"] == 1)
].copy()

missing["auth_seq_id"] = pd.to_numeric(
    missing["auth_seq_id"], errors="coerce"
)

report = []

for chain in ["A", "B"]:

    annotated = missing[
        missing["auth_asym_id"] == chain
    ]

    deposited = set(
        annotated.loc[
            annotated["auth_seq_id"].between(1, 311),
            "auth_seq_id"
        ].astype(int)
    )

    prior = next(
        r for r in previous
        if r["gene"] == "PIM2"
        and r["chain"] == chain
    )

    computed = set(
        prior["missing_canonical_positions"]
    )

    only_computed = sorted(computed - deposited)
    only_deposited = sorted(deposited - computed)

    agreement = computed == deposited

    chain_atoms = atoms[
        (atoms["auth_asym_id"] == chain) &
        (atoms["polymer_flag"] == "Y") &
        (atoms["PDB_model_num"] == 1)
    ]

    result = {
        "chain": chain,
        "computed_missing": len(computed),
        "deposited_missing": len(deposited),
        "shared_positions": len(computed & deposited),
        "only_computed": only_computed,
        "only_deposited": only_deposited,
        "expression_tag_records": int(
            (annotated["auth_seq_id"] == 0).sum()
        ),
        "missing_atom_records": len(chain_atoms),
        "exact_agreement": agreement
    }

    report.append(result)

    print("\n=== PIM2 CHAIN", chain, "===")

    for key, value in result.items():
        print(f"{key}: {value}")

    chain_atoms.to_csv(
        AUDIT / f"PIM2_chain_{chain}_missing_atoms.csv",
        index=False
    )

out = AUDIT / "mapping_crosscheck.json"

out.write_text(
    json.dumps(report, indent=2),
    encoding="utf-8"
)

if all(r["exact_agreement"] for r in report):
    print("\nRESIDUE ANNOTATION CROSSCHECK PASS")
else:
    print("\nRESIDUE ANNOTATION DISCREPANCIES DETECTED")

print("Saved:", out)
