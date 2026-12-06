from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/pharmacology"
OUT = ROOT / "results/figures/pharmacology"

OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(
    DATA / "AP001_ATP_sensitivity_analysis.csv"
)

assert len(df) == 192

observed = df["PIM2_PIM3_ratio"].to_numpy()
estimated = df["hypothetical_Ki_ratio"].to_numpy()

assert np.allclose(
    estimated,
    observed * 51 / 126
)

def classify(values):

    return np.where(
        np.isclose(values, 1, rtol=1e-8, atol=0),
        "Equal",
        np.where(
            values > 1,
            "PIM3 preference",
            "PIM2 preference"
        )
    )

df["observed_preference"] = classify(observed)
df["hypothetical_preference"] = classify(estimated)

df["strict_direction_reversal"] = (
    (
        (observed > 1)
        & (estimated < 1)
    )
    |
    (
        (observed < 1)
        & (estimated > 1)
    )
) & (
    df["observed_preference"].ne("Equal")
    & df["hypothetical_preference"].ne("Equal")
)

labels = [
    "PIM2 preference",
    "Equal",
    "PIM3 preference"
]

transition = pd.crosstab(
    df["observed_preference"],
    df["hypothetical_preference"]
).reindex(
    index=labels,
    columns=labels,
    fill_value=0
)

assert transition.to_numpy().sum() == 192

transition.to_csv(
    DATA / "AP001_preference_transition_matrix.csv"
)

df.to_csv(
    DATA / "AP001_preference_classification.csv",
    index=False
)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False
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


# FIGURE 1: Potency ratio distribution

fig, ax = plt.subplots(figsize=(9, 5.5))

log_observed = np.log10(observed)
log_estimated = np.log10(estimated)

bins = np.linspace(
    min(log_observed.min(), log_estimated.min()),
    max(log_observed.max(), log_estimated.max()),
    26
)

ax.hist(
    log_observed,
    bins=bins,
    alpha=0.60,
    color="#7965A5",
    label="Observed IC50 ratio"
)

ax.hist(
    log_estimated,
    bins=bins,
    alpha=0.60,
    color="#315D83",
    label="Hypothetical Ki ratio"
)

ax.axvline(
    0,
    color="black",
    linestyle="--",
    label="Equal potency"
)

ax.set_xlabel("log10(PIM2 / PIM3 potency ratio)")
ax.set_ylabel("Compound count")
ax.set_title("AP001: ATP normalization sensitivity")
ax.legend()

save(fig, "AP001_ATP_ratio_distributions")


# FIGURE 2: Classification transitions

fig, ax = plt.subplots(figsize=(8, 6))

image = ax.imshow(
    transition.to_numpy(),
    cmap="Blues"
)

ax.set_xticks(
    range(3),
    labels=labels,
    rotation=20,
    ha="right"
)

ax.set_yticks(
    range(3),
    labels=labels
)

threshold = transition.to_numpy().max() / 2

for i in range(3):

    for j in range(3):

        value = transition.iloc[i, j]

        ax.text(
            j,
            i,
            str(value),
            ha="center",
            va="center",
            fontsize=15,
            fontweight="bold",
            color="white" if value > threshold else "black"
        )

ax.set_xlabel("Hypothetical Ki classification")
ax.set_ylabel("Observed IC50 classification")

ax.set_title(
    "AP001: Potency classification transitions"
)

fig.colorbar(
    image,
    ax=ax,
    label="Compound count"
)

save(fig, "AP001_preference_transitions")


# FIGURE 3: Assumption sensitivity

factors = np.linspace(0.1, 1.2, 500)

pim3_fraction = np.array([
    np.mean(observed * f > 1)
    for f in factors
])

fig, ax = plt.subplots(figsize=(9, 5.5))

ax.plot(
    factors,
    pim3_fraction * 100,
    color="#315D83",
    linewidth=2
)

for factor, color, label in [
    (1, "#7965A5", "No normalization"),
    (51/126, "#C68A35", "Competitive model")
]:

    fraction = np.mean(
        observed * factor > 1
    ) * 100

    ax.axvline(
        factor,
        color=color,
        linestyle="--",
        label=f"{label}: {fraction:.1f}%"
    )

    ax.scatter(
        factor,
        fraction,
        color=color,
        s=65,
        zorder=3
    )

ax.set_xlabel("Multiplicative ratio correction")
ax.set_ylabel("Apparent PIM3 preference (%)")
ax.set_ylim(0, 100)
ax.set_title("Selectivity sensitivity to normalization assumptions")
ax.legend()

save(fig, "AP001_normalization_assumption_sensitivity")

print("\n=== PREFERENCE TRANSITION MATRIX ===")
print(transition.to_string())

print(
    "\nStrict preference reversals:",
    df["strict_direction_reversal"].sum()
)

print(
    "Observed equal potency:",
    df["observed_preference"].eq("Equal").sum()
)

print(
    "Hypothetical equal potency:",
    df["hypothetical_preference"].eq("Equal").sum()
)

print("\nPNG figures:", len(list(OUT.glob("AP001*.png"))))
print("SVG figures:", len(list(OUT.glob("AP001*.svg"))))

print("\nAP001 SENSITIVITY VISUALIZATION COMPLETE")
