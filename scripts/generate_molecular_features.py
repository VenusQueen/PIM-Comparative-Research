from pathlib import Path
import pandas as pd
import numpy as np
import json

from rdkit import Chem, rdBase, DataStructs
from rdkit.Chem import (
    Descriptors,
    Lipinski,
    rdMolDescriptors,
    rdFingerprintGenerator
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/cheminformatics"

df = pd.read_csv(
    OUT / "standardized_compound_inventory.csv"
)

ready = df[
    df["eligible_for_ml_features"].eq(True)
    & ~df["duplicate_standardized_identity"].eq(True)
].copy()

ready = ready.sort_values(
    "molecule_chembl_id"
)

generator = rdFingerprintGenerator.GetMorganGenerator(
    radius=2,
    fpSize=2048,
    includeChirality=True
)

descriptors = []
fingerprints = []
identifiers = []

for row in ready.itertuples(index=False):

    mol = Chem.MolFromSmiles(
        row.standardized_smiles
    )

    assert mol is not None

    record = {
        "molecule_chembl_id":
            row.molecule_chembl_id,

        "standardized_smiles":
            row.standardized_smiles,

        "standardized_inchikey":
            row.standardized_inchikey,

        "scaffold_smiles":
            row.scaffold_smiles,

        "MolWt":
            Descriptors.MolWt(mol),

        "ExactMolWt":
            Descriptors.ExactMolWt(mol),

        "MolLogP":
            Descriptors.MolLogP(mol),

        "TPSA":
            rdMolDescriptors.CalcTPSA(mol),

        "HBD":
            Lipinski.NumHDonors(mol),

        "HBA":
            Lipinski.NumHAcceptors(mol),

        "RotatableBonds":
            Lipinski.NumRotatableBonds(mol),

        "HeavyAtomCount":
            mol.GetNumHeavyAtoms(),

        "RingCount":
            rdMolDescriptors.CalcNumRings(mol),

        "AromaticRings":
            rdMolDescriptors.CalcNumAromaticRings(mol),

        "AliphaticRings":
            rdMolDescriptors.CalcNumAliphaticRings(mol),

        "FractionCSP3":
            rdMolDescriptors.CalcFractionCSP3(mol),

        "FormalCharge":
            Chem.GetFormalCharge(mol),

        "MolMR":
            Descriptors.MolMR(mol),

        "BertzCT":
            Descriptors.BertzCT(mol),

        "LabuteASA":
            rdMolDescriptors.CalcLabuteASA(mol),

        "eligible_for_model_training": False
    }

    descriptors.append(record)

    fp = generator.GetFingerprint(mol)

    arr = np.zeros(2048, dtype=np.uint8)

    DataStructs.ConvertToNumpyArray(fp, arr)

    fingerprints.append(arr)
    identifiers.append(row.molecule_chembl_id)

result = pd.DataFrame(descriptors)

matrix = np.asarray(
    fingerprints,
    dtype=np.uint8
)

assert matrix.shape == (len(result), 2048)

assert result["molecule_chembl_id"].is_unique

assert result["standardized_inchikey"].is_unique

assert np.isin(matrix, [0, 1]).all()

numeric = result.select_dtypes(
    include=[np.number]
)

assert np.isfinite(
    numeric.to_numpy()
).all()

result.to_csv(
    OUT / "molecular_descriptors.csv",
    index=False
)

np.savez_compressed(
    OUT / "morgan_fingerprints.npz",
    compound_ids=np.array(identifiers, dtype=str),
    fingerprints=matrix
)

metadata = {
    "rdkit_version": rdBase.rdkitVersion,
    "fingerprint_type": "Morgan",
    "radius": 2,
    "fingerprint_bits": 2048,
    "include_chirality": True,
    "compound_count": len(result),
    "descriptor_count": len(numeric.columns),
    "training_approved": False
}

(OUT / "feature_generation_metadata.json").write_text(
    json.dumps(metadata, indent=2) + "\n",
    encoding="utf-8"
)

print("\n=== MOLECULAR FEATURE SUMMARY ===")

print("Candidate compounds:", len(df))
print("Feature-ready unique molecules:", len(result))
print("Numeric molecular descriptors:",
      len(numeric.columns))

print("Fingerprint matrix shape:", matrix.shape)

print("Missing descriptor values:",
      numeric.isna().sum().sum())

print("Nonbinary fingerprint values:",
      (~np.isin(matrix, [0, 1])).sum())

print("\n=== DESCRIPTOR DISTRIBUTIONS ===")

print(result[[
    "MolWt",
    "MolLogP",
    "TPSA",
    "HBD",
    "HBA",
    "RotatableBonds",
    "FractionCSP3"
]].describe().round(3).to_string())

print("\nTraining-approved molecules: 0")

print("\nMOLECULAR FEATURE GENERATION COMPLETE")
