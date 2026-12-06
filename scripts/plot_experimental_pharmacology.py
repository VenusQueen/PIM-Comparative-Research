from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/figures"

df = pd.read_csv(
    ROOT / "results/pharmacology"
    / "reconciled_potency_comparisons.csv"
)

assert len(df) == 8

def make_label(row):

    label = (
        f"{row.compound} | "
        f"{row.source_year} | "
        f"{row.endpoint}"
    )

    if row.endpoint == "IC50":

        if pd.notna(row.ATP_uM):
            label += f" | {row.ATP_uM/1000:g} mM ATP"

        elif row.compound == "AZD1208":
            label += " | ATP Km"

    return label

df["label"] = df.apply(make_label, axis=1)

def evidence_color(row):

    if row.compound == "PIM447":
        return "#9ca3af"

    if row.compound == "INCB053914":
        return "#c99a45"

    if row.source_year == 2012:
        return "#9ca3af"

    return "#438caa"

df["color"] = df.apply(evidence_color, axis=1)

fig, ax = plt.subplots(figsize=(12, 7))

y = np.arange(len(df))

ax.barh(
    y,
    df["log10_ratio"],
    color=df["color"],
    height=0.60
)

ax.set_yticks(y)
ax.set_yticklabels(df["label"])
ax.invert_yaxis()

ax.axvline(
    0, color="black", linewidth=1
)

for i, row in enumerate(
    df.itertuples(index=False)
):

    v = row.log10_ratio

    ax.text(
        v + (0.035 if v >= 0 else -0.035),
        i,
        f"{row.potency_ratio:.2f}x",
        va="center",
        ha="left" if v >= 0 else "right",
        fontsize=10
    )

ax.set_xlim(-0.6, 2.9)

ax.set_xticks([-0.5, 0, 1, 2])

ax.set_xticklabels([
    "0.32x", "1x", "10x", "100x"
])

ax.set_xlabel(
    "Reported PIM2/PIM3 concentration ratio "
    "(logarithmic scale)"
)

ax.set_title(
    "Assay-dependent pharmacological differences "
    "between PIM2 and PIM3",
    fontweight="bold",
    loc="left"
)

ax.legend(
    handles=[
        Patch(
            color="#438caa",
            label="Primary values; methods review pending"
        ),
        Patch(
            color="#9ca3af",
            label="Primary verification incomplete"
        ),
        Patch(
            color="#c99a45",
            label="Cross-assay comparison only"
        )
    ],
    frameon=False,
    loc="lower right",
    fontsize=9
)

ax.spines[["top", "right"]].set_visible(False)

fig.text(
    0.12, 0.025,
    "Ratios below 1 indicate lower reported PIM2 values; "
    "ratios above 1 indicate lower reported PIM3 values.\n"
    "Different endpoints and assay conditions are not "
    "interchangeable. No fully validated benchmark pairs.",
    fontsize=9
)

fig.tight_layout(rect=[0, 0.10, 1, 1])

filename = "PIM2_PIM3_experimental_pharmacology"

fig.savefig(
    OUT / f"{filename}.png",
    dpi=300,
    bbox_inches="tight"
)

svg = OUT / f"{filename}.svg"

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

print("EXPERIMENTAL PHARMACOLOGY FIGURE COMPLETE")
