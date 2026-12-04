from pathlib import Path
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
AUDIT = RESULTS / "annotation_audit"

scheme = pd.read_csv(
    AUDIT / "pdbx_poly_seq_scheme.csv"
)

mapping = pd.read_csv(
    RESULTS / "residue_mapping.csv"
)

canonical = str(SeqIO.read(
    ROOT / "data/raw/sequences/PIM2_Q9P1W9.fasta",
    "fasta"
).seq)

scheme["canonical_position"] = (
    pd.to_numeric(
        scheme["seq_id"], errors="raise"
    ) - 1
)

scheme = scheme[
    scheme["canonical_position"].between(1, 311)
].copy()

scheme["canonical_aa"] = (
    scheme["canonical_position"].map(
        lambda pos: canonical[int(pos)-1]
    )
)

scheme["deposited_aa"] = (
    scheme["mon_id"].map(seq1)
)

scheme["sequence_match"] = (
    scheme["canonical_aa"] ==
    scheme["deposited_aa"]
)

assert len(scheme) == 622
assert scheme["sequence_match"].all()

for chain in ["A", "B"]:

    deposited = scheme[
        scheme["pdb_strand_id"] == chain
    ].copy()

    prior = mapping[
        (mapping["gene"] == "PIM2") &
        (mapping["chain"] == chain)
    ].copy()

    comparison = prior.merge(
        deposited[
            [
                "canonical_position",
                "pdb_seq_num",
                "deposited_aa"
            ]
        ].rename(columns={
            "canonical_position":
                "deposited_canonical_position"
        }),
        left_on="structure_position",
        right_on="pdb_seq_num",
        how="left",
        validate="one_to_one"
    )

    assert comparison[
        "deposited_canonical_position"
    ].notna().all()

    comparison["position_agreement"] = (
        comparison["canonical_position"] ==
        comparison["deposited_canonical_position"]
    )

    comparison["residue_identity_agreement"] = (
        comparison["structure_aa"] ==
        comparison["deposited_aa"]
    )

    differences = comparison[
        ~comparison["position_agreement"]
    ]

    print(f"\n=== PIM2 CHAIN {chain} ===")
    print("Mapped residues:", len(comparison))
    print("Position discrepancies:", len(differences))
    print(
        "Residue identity agreement:",
        comparison["residue_identity_agreement"].all()
    )

    if not differences.empty:
        print(differences[
            [
                "structure_position",
                "structure_aa",
                "canonical_position",
                "deposited_canonical_position"
            ]
        ].to_string(index=False))

    comparison.to_csv(
        AUDIT / f"PIM2_chain_{chain}_mapping_audit.csv",
        index=False
    )

print("\nDEPOSITED MAPPING AUDIT COMPLETE")
