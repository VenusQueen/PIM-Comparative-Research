from pathlib import Path
import json
import numpy as np
import pandas as pd
import sklearn

from scipy.stats import spearmanr
from sklearn.model_selection import KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import VarianceThreshold
from sklearn.dummy import DummyRegressor
from sklearn.linear_model import Ridge
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import (
    mean_absolute_error,
    mean_squared_error,
    r2_score
)

ROOT = Path(__file__).resolve().parents[1]
PHARM = ROOT / "results/pharmacology"
CHEM = ROOT / "results/cheminformatics"
OUT = ROOT / "results/machine_learning/PIM_QSAR_002"

OUT.mkdir(parents=True, exist_ok=True)

SEED = 42

df = pd.read_csv(
    PHARM / "feature_activity_linkage.csv"
)

ap = df[
    df["review_group"].eq("AP001")
].copy().reset_index(drop=True)

assert len(ap) == 192
assert ap["standardized_inchikey"].is_unique

# Molecular fingerprints

with np.load(
    CHEM / "morgan_fingerprints.npz",
    allow_pickle=False
) as archive:

    ids = archive["compound_ids"]
    matrix = archive["fingerprints"]

lookup = {
    identifier: i
    for i, identifier in enumerate(ids)
}

fingerprints = matrix[
    [
        lookup[identifier]
        for identifier in ap["molecule_chembl_id"]
    ]
]

# Molecular descriptors

descriptor_names = [
    "MolWt",
    "ExactMolWt",
    "MolLogP",
    "TPSA",
    "HBD",
    "HBA",
    "RotatableBonds",
    "HeavyAtomCount",
    "RingCount",
    "AromaticRings",
    "AliphaticRings",
    "FractionCSP3",
    "FormalCharge",
    "MolMR",
    "BertzCT",
    "LabuteASA"
]

descriptors = pd.read_csv(
    CHEM / "molecular_descriptors.csv"
).set_index("molecule_chembl_id")

D = descriptors.loc[
    ap["molecule_chembl_id"],
    descriptor_names
].to_numpy(dtype=float)

X = np.hstack([
    fingerprints.astype(float),
    D
])

assert X.shape == (192, 2064)
assert np.isfinite(X).all()

# Reuse previously audited scaffold splits

audit = pd.read_csv(
    PHARM / "AP001_connectivity_aware_split_audit.csv"
)

assert audit["molecule_chembl_id"].is_unique

fold_lookup = audit.set_index(
    "molecule_chembl_id"
)["test_fold"]

fold_ids = fold_lookup.loc[
    ap["molecule_chembl_id"]
].to_numpy()

groups = audit.set_index(
    "molecule_chembl_id"
).loc[
    ap["molecule_chembl_id"],
    "validation_group"
].to_numpy()

scaffold_splits = []

for fold in range(1, 6):

    train = np.flatnonzero(fold_ids != fold)
    test = np.flatnonzero(fold_ids == fold)

    assert not (
        set(groups[train]) & set(groups[test])
    )

    scaffold_splits.append((train, test))


parent = list(range(len(ap)))

def find(i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i

def union(i, j):
    a, b = find(i), find(j)
    if a != b:
        parent[max(a, b)] = min(a, b)

representation = audit.set_index(
    "molecule_chembl_id"
).loc[
    ap["molecule_chembl_id"]
].reset_index()

for column in [
    "connectivity_block",
    "fingerprint_hash"
]:
    for _, subset in representation.groupby(column):
        indices = subset.index.tolist()
        for j in indices[1:]:
            union(indices[0], j)

random_groups = np.array([
    find(i) for i in range(len(ap))
])

unique_groups = np.unique(random_groups)

rng = np.random.default_rng(SEED)
rng.shuffle(unique_groups)

group_members = {
    g: np.flatnonzero(random_groups == g)
    for g in unique_groups
}

fold_members = [[] for _ in range(5)]

for g in unique_groups:

    smallest = min(
        range(5),
        key=lambda k: len(fold_members[k])
    )

    fold_members[smallest].extend(
        group_members[g].tolist()
    )

random_splits = []

for members in fold_members:

    test = np.array(sorted(members), dtype=int)

    train = np.setdiff1d(
        np.arange(len(ap)), test
    )

    random_splits.append((train, test))

splits = {
    "random": random_splits,
    "scaffold": scaffold_splits
}

# Verify representation separation for both
# experimental validation strategies.

split_records = []

for strategy, fold_list in splits.items():

    coverage = np.zeros(len(ap), dtype=int)

    for fold, (train, test) in enumerate(
        fold_list, start=1
    ):

        coverage[test] += 1

        for column in [
            "connectivity_block",
            "fingerprint_hash"
        ]:

            overlap = (
                set(representation.iloc[train][column])
                & set(representation.iloc[test][column])
            )

            assert not overlap

        if strategy == "scaffold":

            assert not (
                set(groups[train])
                & set(groups[test])
            )

        for i in test:

            split_records.append({
                "molecule_chembl_id":
                    ap.loc[i, "molecule_chembl_id"],
                "validation": strategy,
                "test_fold": fold,
                "validation_group": groups[i],
                "representation_group":
                    random_groups[i]
            })

    assert np.all(coverage == 1)

pd.DataFrame(split_records).to_csv(
    OUT / "validation_assignments.csv",
    index=False
)

print("Revised validation integrity: PASSED")

targets = [
    "PIM2_pIC50",
    "PIM3_pIC50",
    "delta_pIC50_PIM3_minus_PIM2"
]

def make_model(name):

    if name == "MeanBaseline":

        return DummyRegressor(
            strategy="mean"
        )

    if name == "Ridge":

        return Pipeline([
            ("variance", VarianceThreshold()),
            ("scale", StandardScaler()),
            ("model", Ridge(alpha=10.0))
        ])

    if name == "RandomForest":

        return Pipeline([
            ("variance", VarianceThreshold()),
            ("model", RandomForestRegressor(
                n_estimators=300,
                max_features=0.5,
                min_samples_leaf=2,
                random_state=SEED,
                n_jobs=4
            ))
        ])

    raise ValueError(name)

def metrics(y, pred):

    rho = (
        spearmanr(y, pred).statistic
        if np.std(y) > 0
        and np.std(pred) > 0
        else np.nan
    )

    return {
        "MAE": mean_absolute_error(y, pred),
        "RMSE": np.sqrt(
            mean_squared_error(y, pred)
        ),
        "R2": (
            r2_score(y, pred)
            if np.std(y) > 0
            else np.nan
        ),
        "Spearman": rho
    }

model_names = [
    "MeanBaseline",
    "Ridge",
    "RandomForest"
]

fold_results = []
predictions = []
summary = []

print("\n=== PIM-QSAR EXPERIMENT 002 ===")
print("Compounds:", len(ap))
print("Features:", X.shape[1])
print("Scikit-learn:", sklearn.__version__)
print("Expected model fits: 90")

for target in targets:

    y = ap[target].to_numpy(dtype=float)

    assert np.isfinite(y).all()

    for strategy, fold_list in splits.items():

        for name in model_names:

            oof = np.full(len(ap), np.nan)
            coverage = np.zeros(len(ap), dtype=int)

            for fold, (train, test) in enumerate(
                fold_list,
                start=1
            ):

                model = make_model(name)

                model.fit(
                    X[train],
                    y[train]
                )

                pred = model.predict(X[test])

                oof[test] = pred
                coverage[test] += 1

                record = {
                    "target": target,
                    "validation": strategy,
                    "model": name,
                    "fold": fold,
                    "n_train": len(train),
                    "n_test": len(test)
                }

                record.update(
                    metrics(y[test], pred)
                )

                fold_results.append(record)

                for j, index in enumerate(test):

                    predictions.append({
                        "molecule_chembl_id":
                            ap.loc[
                                index,
                                "molecule_chembl_id"
                            ],
                        "scaffold_group":
                            groups[index],
                        "target": target,
                        "validation": strategy,
                        "model": name,
                        "fold": fold,
                        "observed": y[index],
                        "predicted": pred[j],
                        "residual":
                            y[index] - pred[j]
                    })

            assert np.all(coverage == 1)
            assert np.isfinite(oof).all()

            record = {
                "target": target,
                "validation": strategy,
                "model": name,
                "n_compounds": len(ap)
            }

            record.update(metrics(y, oof))

            summary.append(record)

            print(
                target,
                strategy,
                name,
                "MAE:",
                round(record["MAE"], 4),
                "R2:",
                round(record["R2"], 4),
                flush=True
            )

            pd.DataFrame(fold_results).to_csv(
                OUT / "fold_metrics.csv",
                index=False
            )

            pd.DataFrame(predictions).to_csv(
                OUT / "out_of_fold_predictions.csv",
                index=False
            )

            pd.DataFrame(summary).to_csv(
                OUT / "overall_metrics.csv",
                index=False
            )

assert len(fold_results) == 90
assert len(summary) == 18
assert len(predictions) == 3456

metadata = {
    "experiment": "PIM_QSAR_002",
    "assay_group": "AP001",
    "sample_size": len(ap),
    "feature_count": X.shape[1],
    "fingerprint_bits": 2048,
    "descriptor_names": descriptor_names,
    "seed": SEED,
    "sklearn_version": sklearn.__version__,
    "ridge_alpha": 10.0,
    "random_forest_trees": 300,
    "random_forest_min_samples_leaf": 2,
    "random_forest_max_features": 0.5,
    "model_fits": 90,
    "hyperparameter_tuning": False,
    "validation": [
        "representation_grouped_random_5fold",
        "connectivity_aware_scaffold_5fold"
    ],
    "evidence_status":
        "exploratory_assay_specific",
    "intrinsic_selectivity_validated": False,
    "strict_benchmark_eligible": False
}

(OUT / "experiment_metadata.json").write_text(
    json.dumps(metadata, indent=2),
    encoding="utf-8"
)

print("\n=== OVERALL MODEL PERFORMANCE ===")

print(
    pd.DataFrame(summary)
    .round(4)
    .to_string(index=False)
)

print("\nModel fits:", len(fold_results))
print("Configurations:", len(summary))
print("Out-of-fold predictions:", len(predictions))
print("Strict benchmark models: 0")

print("\nPIM-QSAR EXPERIMENT 002 COMPLETE")
