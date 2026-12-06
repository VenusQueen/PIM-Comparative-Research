from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results/cheminformatics"
OUT = ROOT / "results/figures/cheminformatics"

OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(
    DATA / "chemical_diversity_inventory.csv"
)

scaffolds = pd.read_csv(
    DATA / "scaffold_family_summary.csv"
)

with np.load(
    DATA / "morgan_fingerprints.npz",
    allow_pickle=False
) as archive:

    ids = archive["compound_ids"]
    matrix = archive["fingerprints"]

assert len(df) == 870

assert np.array_equal(
    ids,
    df["molecule_chembl_id"].to_numpy(dtype=str)
)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.titleweight": "bold",
    "savefig.dpi": 300
})

BLUE = "#315D83"
TEAL = "#318C87"
PURPLE = "#7965A5"
GOLD = "#C68A35"
GRAY = "#AAB4BF"

def save(fig, name):

    fig.tight_layout()

    for extension in ["png", "svg"]:

        fig.savefig(
            OUT / f"{name}.{extension}",
            bbox_inches="tight",
            facecolor="white"
        )

    plt.close(fig)

    print("SAVED:", name, flush=True)


# FIGURE 1: Molecular descriptors

features = [
    ("MolWt", "Molecular weight (Da)", 500),
    ("MolLogP", "Calculated LogP", 5),
    ("TPSA", "TPSA (Angstrom squared)", 140),
    ("HBD", "Hydrogen bond donors", 5),
    ("HBA", "Hydrogen bond acceptors", 10),
    ("RotatableBonds", "Rotatable bonds", 10)
]

fig, axes = plt.subplots(
    2, 3,
    figsize=(13, 7.5)
)

for ax, (column, label, threshold) in zip(
    axes.ravel(), features
):

    ax.hist(
        df[column],
        bins=25,
        color=BLUE,
        edgecolor="white"
    )

    ax.axvline(
        threshold,
        color=GOLD,
        linestyle="--",
        linewidth=1.5,
        label="Screening threshold"
    )

    ax.set_xlabel(label)
    ax.set_ylabel("Compound count")
    ax.legend(fontsize=8)

fig.suptitle(
    "Physicochemical properties of 870 PIM inhibitor candidates",
    fontsize=15
)

save(fig, "01_molecular_descriptor_distributions")


# FIGURE 2: Scaffold families

top = scaffolds.head(15).copy()

top.insert(
    0,
    "scaffold_id",
    [f"SC{i:03d}" for i in range(1, len(top)+1)]
)

top.to_csv(
    DATA / "top15_scaffold_mapping.csv",
    index=False
)

fig, ax = plt.subplots(figsize=(9, 6))

ordered = top.iloc[::-1]

ax.barh(
    ordered["scaffold_id"],
    ordered["compound_count"],
    color=BLUE
)

ax.set_xlabel("Compound count")
ax.set_ylabel("Ranked scaffold family")

ax.set_title(
    "Most populated chemical scaffold families"
)

save(fig, "02_scaffold_family_distribution")


# FIGURE 3: Nearest-neighbor similarity

fig, ax = plt.subplots(figsize=(9, 5))

ax.hist(
    df["nearest_neighbor_similarity"],
    bins=np.linspace(0, 1, 26),
    color=PURPLE,
    edgecolor="white"
)

median = df[
    "nearest_neighbor_similarity"
].median()

ax.axvline(
    median,
    color=BLUE,
    linestyle="--",
    linewidth=2,
    label=f"Median = {median:.4f}"
)

ax.axvline(
    0.90,
    color=GOLD,
    linestyle=":",
    linewidth=2,
    label="High similarity threshold = 0.90"
)

ax.set_xlim(0, 1)
ax.set_xlabel("Nearest-neighbor Tanimoto similarity")
ax.set_ylabel("Compound count")
ax.set_title("Local molecular similarity")
ax.legend()

save(fig, "03_nearest_neighbor_similarity")


# FIGURE 4: Physicochemical chemical space

fig, ax = plt.subplots(figsize=(9, 6))

points = ax.scatter(
    df["MolWt"],
    df["MolLogP"],
    c=df["TPSA"],
    cmap="viridis",
    s=25,
    alpha=0.75,
    edgecolors="none"
)

ax.axvline(
    500,
    color=GOLD,
    linestyle="--"
)

ax.axhline(
    5,
    color=GOLD,
    linestyle="--"
)

fig.colorbar(
    points,
    ax=ax,
    label="TPSA (Angstrom squared)"
)

ax.set_xlabel("Molecular weight (Da)")
ax.set_ylabel("Calculated LogP")
ax.set_title("Physicochemical chemical space")

save(fig, "04_physicochemical_chemical_space")


# FIGURE 5: Fingerprint PCA
# Unsupervised visualization only

print(
    "\nCalculating fingerprint PCA...",
    flush=True
)

X = matrix.astype(np.float64)

X -= X.mean(
    axis=0,
    keepdims=True
)

U, S, VT = np.linalg.svd(
    X,
    full_matrices=False
)

coordinates = U[:, :2] * S[:2]

# Resolve arbitrary PCA sign orientation

for k in range(2):

    largest = np.argmax(
        np.abs(VT[k])
    )

    if VT[k, largest] < 0:
        coordinates[:, k] *= -1

variance = S**2

explained = (
    variance[:2] / variance.sum()
) * 100

pca = pd.DataFrame({
    "molecule_chembl_id": ids,
    "PC1": coordinates[:, 0],
    "PC2": coordinates[:, 1],
    "scaffold_group": df["scaffold_group"]
})

pca.to_csv(
    DATA / "fingerprint_pca_coordinates.csv",
    index=False
)

fig, ax = plt.subplots(figsize=(10, 7))

top_groups = scaffolds.head(5)[
    "scaffold_group"
].tolist()

other = ~pca["scaffold_group"].isin(top_groups)

ax.scatter(
    pca.loc[other, "PC1"],
    pca.loc[other, "PC2"],
    color=GRAY,
    s=20,
    alpha=0.45,
    label="Other scaffolds"
)

palette = [
    BLUE,
    TEAL,
    PURPLE,
    GOLD,
    "#B45D6C"
]

for i, group in enumerate(top_groups):

    mask = pca["scaffold_group"].eq(group)

    ax.scatter(
        pca.loc[mask, "PC1"],
        pca.loc[mask, "PC2"],
        color=palette[i],
        s=30,
        alpha=0.8,
        label=f"SC{i+1:03d} (n={mask.sum()})"
    )

ax.set_xlabel(
    f"PC1 ({explained[0]:.2f}% variance)"
)

ax.set_ylabel(
    f"PC2 ({explained[1]:.2f}% variance)"
)

ax.set_title(
    "Morgan fingerprint chemical space"
)

ax.legend(fontsize=9)

save(fig, "05_morgan_fingerprint_pca")


# FIGURE 6: Drug-likeness screening

labels = [
    "Zero Lipinski violations",
    "At most one Lipinski violation",
    "Veber screening"
]

passed = np.array([
    df["Lipinski_zero_violations"].sum(),
    df["Lipinski_violations"].le(1).sum(),
    df["Veber_screen_pass"].sum()
])

failed = len(df) - passed

fig, ax = plt.subplots(figsize=(10, 4.5))

ax.barh(
    labels,
    passed,
    color=TEAL,
    label="Meets criterion"
)

ax.barh(
    labels,
    failed,
    left=passed,
    color=GRAY,
    label="Does not meet criterion"
)

for i, n in enumerate(passed):

    ax.text(
        n / 2,
        i,
        f"{n} ({n/len(df):.1%})",
        ha="center",
        va="center",
        color="white",
        fontweight="bold"
    )

ax.set_xlim(0, len(df))
ax.set_xlabel("Compound count")
ax.set_title("Conventional drug-likeness screening")
ax.legend(
    loc="upper center",
    bbox_to_anchor=(0.5, -0.20),
    ncol=2
)

save(fig, "06_drug_likeness_screening")

print("\n=== CHEMICAL SPACE SUMMARY ===")

print("Compounds:", len(df))
print("PC1 explained variance:", round(explained[0], 4))
print("PC2 explained variance:", round(explained[1], 4))
print("Combined variance:", round(explained.sum(), 4))

print("PNG figures:", len(list(OUT.glob("*.png"))))
print("SVG figures:", len(list(OUT.glob("*.svg"))))

print("Output directory:", OUT)

print("\nCHEMICAL SPACE VISUALIZATION COMPLETE")
