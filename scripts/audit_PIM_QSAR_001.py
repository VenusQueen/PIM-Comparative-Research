from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

OUT = ROOT / "results/machine_learning/PIM_QSAR_001"
PHARM = ROOT / "results/pharmacology"

pred = pd.read_csv(
    OUT / "out_of_fold_predictions.csv"
)

folds = pd.read_csv(
    OUT / "fold_metrics.csv"
)

audit = pd.read_csv(
    PHARM / "AP001_scaffold_split_audit.csv"
)

assert len(pred) == 3456
assert len(folds) == 90

scaffold = pred[
    pred["validation"].eq("scaffold")
].copy()

scaffold = scaffold.merge(
    audit[[
        "molecule_chembl_id",
        "test_fold",
        "max_training_similarity"
    ]],
    on="molecule_chembl_id",
    how="left",
    validate="many_to_one"
)

assert len(scaffold) == 1728

assert (
    scaffold["fold"]
    == scaffold["test_fold"]
).all()

assert scaffold[
    "max_training_similarity"
].notna().all()

scaffold["absolute_error"] = np.abs(
    scaffold["observed"]
    - scaffold["predicted"]
)

scaffold["squared_error"] = (
    scaffold["observed"]
    - scaffold["predicted"]
) ** 2

scaffold["similarity_band"] = pd.cut(
    scaffold["max_training_similarity"],
    bins=[0, 0.6, 0.7, 0.8, 0.9, 1.000001],
    labels=[
        "<0.60",
        "0.60-0.70",
        "0.70-0.80",
        "0.80-0.90",
        ">=0.90"
    ],
    right=False,
    include_lowest=True
)

print("\n=== FOLD-LEVEL PERFORMANCE ===")

scaffold_folds = folds[
    folds["validation"].eq("scaffold")
].copy()

print(
    scaffold_folds[[
        "target",
        "model",
        "fold",
        "n_test",
        "MAE",
        "RMSE",
        "R2",
        "Spearman"
    ]].round(4).to_string(index=False)
)

print("\n=== LARGEST WITHHELD SCAFFOLD ===")

largest = scaffold_folds[
    scaffold_folds["fold"].eq(1)
]

print(
    largest[[
        "target",
        "model",
        "n_test",
        "MAE",
        "RMSE",
        "R2",
        "Spearman"
    ]].round(4).to_string(index=False)
)

largest.to_csv(
    OUT / "largest_scaffold_performance.csv",
    index=False
)

similarity_summary = scaffold.groupby(
    ["target", "model", "similarity_band"],
    observed=True
).agg(
    compounds=("molecule_chembl_id", "count"),
    MAE=("absolute_error", "mean"),
    MSE=("squared_error", "mean"),
    median_similarity=(
        "max_training_similarity", "median"
    )
).reset_index()

similarity_summary["RMSE"] = np.sqrt(
    similarity_summary.pop("MSE")
)

similarity_summary.to_csv(
    OUT / "similarity_stratified_performance.csv",
    index=False
)

print("\n=== ERROR BY CHEMICAL SIMILARITY ===")

print(
    similarity_summary
    .round(4)
    .to_string(index=False)
)

macro = scaffold_folds.groupby(
    ["target", "model"]
).agg(
    mean_fold_MAE=("MAE", "mean"),
    std_fold_MAE=("MAE", "std"),
    mean_fold_R2=("R2", "mean"),
    worst_fold_MAE=("MAE", "max"),
    worst_fold_R2=("R2", "min")
).reset_index()

macro.to_csv(
    OUT / "macro_fold_performance.csv",
    index=False
)

print("\n=== MACRO FOLD PERFORMANCE ===")
print(macro.round(4).to_string(index=False))

scaffold.to_csv(
    OUT / "scaffold_prediction_reliability.csv",
    index=False
)

worst = scaffold[
    scaffold["model"].ne("MeanBaseline")
].sort_values(
    "absolute_error",
    ascending=False
)

worst.groupby(
    ["target", "model"]
).head(10).to_csv(
    OUT / "largest_prediction_errors.csv",
    index=False
)

print("\nPrediction records audited:", len(scaffold))
print("Additional model fits: 0")
print("Strict benchmark models: 0")

print("\nPIM-QSAR RELIABILITY AUDIT COMPLETE")
