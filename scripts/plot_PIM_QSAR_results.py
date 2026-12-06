from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
ML = ROOT / "results/machine_learning"

OUT = ROOT / "results/figures/machine_learning"
OUT.mkdir(parents=True, exist_ok=True)

E1 = ML / "PIM_QSAR_001"
E2 = ML / "PIM_QSAR_002"

m1 = pd.read_csv(E1 / "overall_metrics.csv")
m2 = pd.read_csv(E2 / "overall_metrics.csv")

pred = pd.read_csv(
    E2 / "out_of_fold_predictions.csv"
)

folds = pd.read_csv(
    E2 / "fold_metrics.csv"
)

audit = pd.read_csv(
    ROOT / "results/pharmacology"
    / "AP001_connectivity_aware_split_audit.csv"
)

assert len(m1) == 18
assert len(m2) == 18
assert len(pred) == 3456
assert len(folds) == 90
assert len(audit) == 192

targets = [
    "PIM2_pIC50",
    "PIM3_pIC50",
    "delta_pIC50_PIM3_minus_PIM2"
]

labels = [
    "PIM2 potency",
    "PIM3 potency",
    "Comparative potency"
]

models = [
    "MeanBaseline",
    "Ridge",
    "RandomForest"
]

model_labels = [
    "Mean baseline",
    "Ridge",
    "Random forest"
]

colors = [
    "#A5ADB5",
    "#315D83",
    "#8267A5"
]

selected = {
    targets[0]: "Ridge",
    targets[1]: "Ridge",
    targets[2]: "RandomForest"
}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titlesize": 12
})

def save(fig, name):

    fig.tight_layout()

    for ext in ["png", "svg"]:

        fig.savefig(
            OUT / f"{name}.{ext}",
            dpi=300,
            bbox_inches="tight",
            facecolor="white"
        )

    plt.close(fig)

    print("SAVED:", name)


# FIGURE 1: Corrected scaffold performance

fig, ax = plt.subplots(figsize=(10, 6))

x = np.arange(3)
width = 0.23

for j, model in enumerate(models):

    values = [
        m2.loc[
            m2["target"].eq(t)
            & m2["validation"].eq("scaffold")
            & m2["model"].eq(model),
            "R2"
        ].iloc[0]
        for t in targets
    ]

    bars = ax.bar(
        x + (j-1)*width,
        values,
        width,
        label=model_labels[j],
        color=colors[j]
    )

    ax.bar_label(
        bars,
        fmt="%.2f",
        fontsize=9,
        padding=3
    )

ax.axhline(0, color="black", linewidth=0.8)
ax.set_xticks(x, labels=labels)
ax.set_ylabel("Out-of-fold R-squared")
ax.set_ylim(-0.45, 0.6)
ax.set_title(
    "Connectivity-aware scaffold validation"
)
ax.legend()

save(fig, "01_corrected_scaffold_performance")


# FIGURE 2: Validation correction comparison

fig, ax = plt.subplots(figsize=(10, 5.5))

old = []
new = []

for t in targets:

    model = selected[t]

    for frame, storage in [
        (m1, old),
        (m2, new)
    ]:

        storage.append(
            frame.loc[
                frame["target"].eq(t)
                & frame["model"].eq(model)
                & frame["validation"].eq("scaffold"),
                "R2"
            ].iloc[0]
        )

b1 = ax.bar(
    x - 0.18,
    old,
    0.36,
    label="Original validation",
    color="#A5ADB5"
)

b2 = ax.bar(
    x + 0.18,
    new,
    0.36,
    label="Connectivity-aware validation",
    color="#315D83"
)

ax.bar_label(b1, fmt="%.3f", padding=3)
ax.bar_label(b2, fmt="%.3f", padding=3)

ax.set_xticks(x, labels=labels)
ax.set_ylabel("Out-of-fold R-squared")
ax.set_ylim(0, 0.6)
ax.set_title("Effect of revised validation design")
ax.legend()

save(fig, "02_validation_correction_comparison")


# FIGURE 3: Random versus scaffold CV

fig, ax = plt.subplots(figsize=(10, 5.5))

random_scores = []
scaffold_scores = []

for t in targets:

    model = selected[t]

    for strategy, storage in [
        ("random", random_scores),
        ("scaffold", scaffold_scores)
    ]:

        storage.append(
            m2.loc[
                m2["target"].eq(t)
                & m2["model"].eq(model)
                & m2["validation"].eq(strategy),
                "R2"
            ].iloc[0]
        )

b1 = ax.bar(
    x - 0.18,
    random_scores,
    0.36,
    label="Representation-grouped random CV",
    color="#8267A5"
)

b2 = ax.bar(
    x + 0.18,
    scaffold_scores,
    0.36,
    label="Connectivity-aware scaffold CV",
    color="#315D83"
)

ax.bar_label(b1, fmt="%.3f", padding=3)
ax.bar_label(b2, fmt="%.3f", padding=3)

ax.set_xticks(x, labels=labels)
ax.set_ylabel("Out-of-fold R-squared")
ax.set_ylim(0, 0.7)
ax.set_title("Sensitivity to validation strategy")
ax.legend()

save(fig, "03_random_vs_scaffold_validation")


# Selected exploratory models

parts = []

for t in targets:

    parts.append(
        pred[
            pred["target"].eq(t)
            & pred["model"].eq(selected[t])
            & pred["validation"].eq("scaffold")
        ]
    )

p = pd.concat(
    parts,
    ignore_index=True
)

assert len(p) == 576

p = p.merge(
    audit[[
        "molecule_chembl_id",
        "test_fold",
        "max_training_similarity"
    ]],
    on="molecule_chembl_id",
    validate="many_to_one"
)

assert (p["fold"] == p["test_fold"]).all()

p["absolute_error"] = (
    p["observed"] - p["predicted"]
).abs()


# FIGURE 4: Observed versus predicted

fig, axes = plt.subplots(
    1, 3,
    figsize=(15, 5)
)

for ax, t, label in zip(
    axes, targets, labels
):

    sub = p[p["target"].eq(t)]

    low = min(
        sub["observed"].min(),
        sub["predicted"].min()
    )

    high = max(
        sub["observed"].max(),
        sub["predicted"].max()
    )

    ax.scatter(
        sub["observed"],
        sub["predicted"],
        s=23,
        alpha=0.65,
        color="#315D83"
    )

    ax.plot(
        [low, high],
        [low, high],
        "--",
        color="black",
        linewidth=1
    )

    ax.set_xlim(low-0.05, high+0.05)
    ax.set_ylim(low-0.05, high+0.05)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Observed activity")
    ax.set_ylabel("Predicted activity")

    score = m2.loc[
        m2["target"].eq(t)
        & m2["model"].eq(selected[t])
        & m2["validation"].eq("scaffold"),
        "R2"
    ].iloc[0]

    ax.set_title(
        f"{label}\n{selected[t]}, R2={score:.3f}"
    )

save(fig, "04_observed_vs_predicted")


# FIGURE 5: Prediction errors and similarity

fig, axes = plt.subplots(
    1, 3,
    figsize=(15, 4.8)
)

for ax, t, label in zip(
    axes, targets, labels
):

    sub = p[p["target"].eq(t)]

    ax.scatter(
        sub["max_training_similarity"],
        sub["absolute_error"],
        s=23,
        alpha=0.65,
        color="#315D83"
    )

    ax.set_xlabel(
        "Nearest-training Tanimoto similarity"
    )

    ax.set_ylabel("Absolute prediction error")
    ax.set_title(label)

save(fig, "05_similarity_and_prediction_error")


# FIGURE 6: Fold-level reliability

fig, axes = plt.subplots(
    1, 3,
    figsize=(15, 4.8)
)

for ax, t, label in zip(
    axes, targets, labels
):

    sub = folds[
        folds["target"].eq(t)
        & folds["validation"].eq("scaffold")
    ]

    for model, color, model_label in zip(
        models, colors, model_labels
    ):

        q = sub[
            sub["model"].eq(model)
        ].sort_values("fold")

        ax.plot(
            q["fold"],
            q["MAE"],
            marker="o",
            linewidth=1.8,
            color=color,
            label=model_label
        )

    ax.set_xticks(range(1, 6))
    ax.set_xlabel("Held-out fold")
    ax.set_ylabel("Mean absolute error")
    ax.set_title(label)
    ax.legend(fontsize=8)

save(fig, "06_fold_level_reliability")


# Preserve the figure-level analysis data

p.to_csv(
    OUT / "selected_model_predictions.csv",
    index=False
)

comparison = m1.merge(
    m2,
    on=["target", "validation", "model"],
    suffixes=("_001", "_002"),
    validate="one_to_one"
)

comparison["R2_change"] = (
    comparison["R2_002"]
    - comparison["R2_001"]
)

comparison["MAE_change"] = (
    comparison["MAE_002"]
    - comparison["MAE_001"]
)

comparison.to_csv(
    OUT / "experiment_comparison.csv",
    index=False
)

print("\n=== FIGURE GENERATION SUMMARY ===")

print("Experiments compared: 2")
print("Total completed model fits: 180")
print("Selected prediction records:", len(p))
print("PNG figures:", len(list(OUT.glob("*.png"))))
print("SVG figures:", len(list(OUT.glob("*.svg"))))
print("Additional model fits: 0")

print("\nQSAR MANUSCRIPT FIGURES COMPLETE")
