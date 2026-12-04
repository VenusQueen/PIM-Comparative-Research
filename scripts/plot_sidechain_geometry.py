from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "figures"

df = pd.read_csv(
    RESULTS / "binding_pocket"
    / "nonconserved_sidechain_geometry.csv"
)

df["residue_pair"] = (
    df["PIM2_aa"] +
    df["PIM2_position"].astype(str) +
    " > " +
    df["PIM3_aa"] +
    df["PIM3_position"].astype(str)
)

pivot = df.pivot(
    index="residue_pair",
    columns="PIM2_chain",
    values="distance_difference_A"
)

assert len(pivot) == 10

pivot["mean"] = pivot[["A", "B"]].mean(axis=1)
pivot = pivot.sort_values("mean")

fig, ax = plt.subplots(figsize=(10, 7))

y = np.arange(len(pivot))

ax.barh(
    y - 0.18,
    pivot["A"],
    height=0.34,
    color="#438caa",
    label="Chain A"
)

ax.barh(
    y + 0.18,
    pivot["B"],
    height=0.34,
    color="#9775cc",
    label="Chain B"
)

ax.set_yticks(y)

ax.set_yticklabels([
    label + "*" if label.startswith("K40")
    else label
    for label in pivot.index
])

ax.axvline(
    0, color="black", linewidth=0.8
)

ax.set_xlabel(
    "Change in minimum side-chain reference distance (Å)"
)

ax.set_title(
    "Comparative side-chain geometry near the "
    "PIM2 inhibitor-contact region",
    loc="left",
    fontweight="bold"
)

ax.legend(frameon=False)

ax.spines[["top", "right"]].set_visible(False)

fig.text(
    0.12, 0.025,
    "* K40 has incomplete experimental side-chain coordinates.\n"
    "Distances reference experimental PIM2-bound 3YR; "
    "PIM3 is a predicted structure, not a docked complex.",
    fontsize=9
)

fig.tight_layout(rect=[0, 0.10, 1, 1])

fig.savefig(
    OUT / "PIM2_PIM3_sidechain_geometry.png",
    dpi=300,
    bbox_inches="tight"
)

svg = OUT / "PIM2_PIM3_sidechain_geometry.svg"

fig.savefig(svg, bbox_inches="tight")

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

print("SIDECHAIN GEOMETRY FIGURE COMPLETE")
