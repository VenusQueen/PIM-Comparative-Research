from pathlib import Path
import pandas as pd
from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/cheminformatics"

OUT.mkdir(parents=True, exist_ok=True)

activity = pd.read_csv(
    ROOT / "results/pharmacology"
    / "expanded_activity_review_queue.csv",
    low_memory=False
)

pairs = pd.read_csv(
    ROOT / "results/pharmacology"
    / "same_document_activity_pairs.csv"
)

compound_ids = sorted(
    pairs["molecule_chembl_id"].unique()
)

records = []

for identifier in compound_ids:

    subset = activity[
        activity["molecule_chembl_id"].eq(identifier)
    ]

    smiles_values = (
        subset["canonical_smiles"]
        .dropna()
        .astype(str)
        .str.strip()
    )

    smiles_values = sorted(
        set(s for s in smiles_values if s)
    )

    record = {
        "molecule_chembl_id": identifier,
        "original_smiles": "",
        "original_inchikey": "",
        "standardized_smiles": "",
        "standardized_inchikey": "",
        "fragment_count": None,
        "heavy_atoms_removed": None,
        "scaffold_smiles": "",
        "structure_status": "pending",
        "eligible_for_ml_features": False,
        "eligible_for_model_training": False
    }

    if not smiles_values:

        record["structure_status"] = "missing_smiles"
        records.append(record)
        continue

    if len(smiles_values) != 1:

        record["structure_status"] = "conflicting_smiles"
        records.append(record)
        continue

    smiles = smiles_values[0]
    record["original_smiles"] = smiles

    try:

        mol = Chem.MolFromSmiles(smiles)

        if mol is None:
            raise ValueError("SMILES parsing failed")

        fragments = Chem.GetMolFrags(mol)

        record["fragment_count"] = len(fragments)

        record["original_inchikey"] = (
            Chem.MolToInchiKey(mol)
        )

        cleaned = rdMolStandardize.Cleanup(mol)

        parent = rdMolStandardize.FragmentParent(
            cleaned
        )

        Chem.SanitizeMol(parent)

        standardized = Chem.MolToSmiles(
            parent,
            canonical=True,
            isomericSmiles=True
        )

        record["standardized_smiles"] = standardized

        record["standardized_inchikey"] = (
            Chem.MolToInchiKey(parent)
        )

        record["heavy_atoms_removed"] = (
            mol.GetNumHeavyAtoms()
            - parent.GetNumHeavyAtoms()
        )

        scaffold = MurckoScaffold.GetScaffoldForMol(
            parent
        )

        record["scaffold_smiles"] = (
            Chem.MolToSmiles(scaffold)
        )

        if len(fragments) > 1:

            record["structure_status"] = (
                "multicomponent_parent_review_pending"
            )

        elif record["heavy_atoms_removed"] != 0:

            record["structure_status"] = (
                "atom_count_change_review_pending"
            )

        elif (
            record["original_inchikey"]
            != record["standardized_inchikey"]
        ):

            record["structure_status"] = (
                "identity_change_review_pending"
            )

        elif not record["standardized_inchikey"]:

            record["structure_status"] = (
                "missing_inchikey"
            )

        else:

            record["structure_status"] = (
                "single_component_structure_pass"
            )

            record["eligible_for_ml_features"] = True

    except Exception as exc:

        record["structure_status"] = (
            "processing_failed"
        )

        record["error"] = str(exc)

    records.append(record)

df = pd.DataFrame(records)

df["duplicate_standardized_identity"] = (
    df["standardized_inchikey"].ne("")
    & df["standardized_inchikey"].duplicated(
        keep=False
    )
)

df.to_csv(
    OUT / "standardized_compound_inventory.csv",
    index=False
)

review = df[
    ~df["eligible_for_ml_features"]
    | df["duplicate_standardized_identity"]
].copy()

review.to_csv(
    OUT / "chemical_structure_review_queue.csv",
    index=False
)

print("\n=== MOLECULAR STANDARDIZATION ===")

print("RDKit version:", rdBase.rdkitVersion)

print(df["structure_status"].value_counts().to_string())

print("\nTotal compound candidates:", len(df))

print(
    "Feature-ready molecules:",
    df["eligible_for_ml_features"].sum()
)

print(
    "Multicomponent structures:",
    df["fragment_count"].gt(1).sum()
)

print(
    "Duplicate identity records:",
    df["duplicate_standardized_identity"].sum()
)

print(
    "Unique nonempty scaffolds:",
    df.loc[
        df["scaffold_smiles"].ne(""),
        "scaffold_smiles"
    ].nunique()
)

print("Structures requiring review:", len(review))

print("Training-approved molecules: 0")

print("\nMOLECULAR STANDARDIZATION COMPLETE")
