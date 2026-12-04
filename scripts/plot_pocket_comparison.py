from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "figures"

OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(
    RESULTS / "binding_pocket"
    / "integrated_pocket_evidence.csv"
)

fig, axes = plt.subplots(
    1, 3, figsize=(16, 5.5)
)

# Panel A: Sequence conservation

labels = [
    "Overall",
    "First A",
    "First B",
    "Outer A",
    "Outer B"
]

values = [100 * 185 / 309]

for shell in ["First shell", "Outer shell"]:
    for chain in ["A", "B"]:

        subset = df[
            (df["PIM2_chain"] == chain) &
            (df["shell"] == shell)
        ]

        values.append(
            100 * subset["identical"].eq(True).sum()
            / len(subset)
        )

ax = axes[0]

bars = ax.bar(
    labels, values,
    color=[
        "#64748b",
        "#319782",
        "#319782",
        "#d49a40",
        "#d49a40"
    ]
)

ax.bar_label(
    bars,
    labels=[f"{v:.1f}%" for v in values],
    fontsize=9
)

ax.set_ylim(0, 112)
ax.set_ylabel("Sequence identity (%)")
ax.set_title("A. Sequence conservation",
             loc="left", fontweight="bold")
ax.tick_params(axis="x", rotation=30)

# Panel B: Distance and structural deviation

ax = axes[1]

for chain, marker in [("A", "o"), ("B", "^")]:

    subset = df[df["PIM2_chain"] == chain]

    for conserved, color in [
        (True, "#319782"),
        (False, "#d49a40")
    ]:

        group = subset[
            subset["identical"].eq(conserved)
        ]

        ax.scatter(
            group["distance_A"],
            group["CA_distance_A"],
            color=color,
            marker=marker,
            alpha=0.75,
            s=28
        )

ax.axvline(
    5, color="gray", linestyle="--"
)

ax.set_xlabel("Observed ligand distance (Å)")
ax.set_ylabel("C-alpha deviation (Å)")
ax.set_title("B. Local structural evidence",
             loc="left", fontweight="bold")

# Panel C: Nonconserved neighborhood

ax = axes[2]

candidates = df[
    df["identical"].eq(False)
].copy()

candidates["substitution"] = (
    candidates["PIM2_aa"] +
    candidates["PIM2_position"].astype(str) +
    " > " +
    candidates["PIM3_aa"] +
    candidates["PIM3_position"].astype(str)
)

pivot = candidates.pivot(
    index="substitution",
    columns="PIM2_chain",
    values="CA_distance_A"
)

pivot = pivot.sort_values("B")

y = np.arange(len(pivot))

ax.barh(
    y - 0.17, pivot["A"],
    height=0.32,
    color="#438caa",
    label="Chain A"
)

ax.barh(
    y + 0.17, pivot["B"],
    height=0.32,
    color="#9775cc",
    label="Chain B"
)

ax.set_yticks(y)
ax.set_yticklabels(pivot.index)

ax.set_xlabel("C-alpha deviation (Å)")
ax.set_title("C. Outer-shell substitutions",
             loc="left", fontweight="bold")

ax.legend(frameon=False)

for ax in axes:
    ax.spines[["top", "right"]].set_visible(False)

fig.suptitle(
    "Comparative structural environment of the "
    "PIM2 inhibitor-contact region",
    fontsize=15,
    fontweight="bold"
)

fig.tight_layout()

fig.savefig(
    OUT / "PIM2_PIM3_pocket_comparison.png",
    dpi=300,
    bbox_inches="tight"
)

svg = OUT / "PIM2_PIM3_pocket_comparison.svg"

fig.savefig(
    svg,
    bbox_inches="tight"
)

svg.write_text(
    "\n".join(
        line.rstrip()
        for line in svg.read_text(
            encoding="utf-8"
        ).splitlines()
    ) + "\n",
    encoding="utf-8"
)

plt.close(fig)

print("POCKET COMPARISON FIGURE COMPLETE")
print("Saved:", OUT)
