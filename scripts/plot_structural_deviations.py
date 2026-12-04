from pathlib import Path
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
SUPER = RESULTS / "structural_superposition"
FIGURES = RESULTS / "figures"

FIGURES.mkdir(parents=True, exist_ok=True)

fig, axes = plt.subplots(
    2, 1,
    figsize=(13, 8),
    sharex=True,
    sharey=True
)

colors = {"A": "#438caa", "B": "#9775cc"}

records = []

for ax, chain in zip(axes, ["A", "B"]):

    df = pd.read_csv(
        SUPER / f"chain_{chain}_plddt_0_deviations.csv"
    ).sort_values("PIM2_position")

    assert df["PIM2_position"].is_unique
    assert df["CA_distance_A"].ge(0).all()

    ax.scatter(
        df["PIM2_position"],
        df["CA_distance_A"],
        color=colors[chain],
        s=16,
        alpha=0.85
    )

    ax.axhline(
        2.0, color="#B45309",
        linestyle="--",
        linewidth=0.8
    )

    ax.axhline(
        1.0, color="gray",
        linestyle=":",
        linewidth=0.7
    )

    ax.set_title(
        f"PIM2 Chain {chain} vs. PIM3",
        loc="left", fontweight="bold"
    )

    ax.set_ylabel("C-alpha deviation (Å)")
    ax.spines[["top", "right"]].set_visible(False)

    high = df[df["CA_distance_A"] >= 2.0].copy()
    high["PIM2_chain"] = chain

    records.append(high)

    print(f"\n=== CHAIN {chain} ===")
    print("Fitted residue pairs:", len(df))
    print("Deviations >= 2 A:", len(high))

    print("\nTop 10 structural deviations:")

    print(
        df.nlargest(10, "CA_distance_A")
        .to_string(index=False)
    )

axes[-1].set_xlabel("PIM2 canonical residue position")
axes[-1].set_xlim(1, 311)

fig.suptitle(
    "Residue-level structural deviations: PIM2 vs PIM3",
    fontsize=14, fontweight="bold"
)

fig.tight_layout()

fig.savefig(
    FIGURES / "PIM2_PIM3_structural_deviations.png",
    dpi=300, bbox_inches="tight"
)

svg = FIGURES / "PIM2_PIM3_structural_deviations.svg"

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

pd.concat(records, ignore_index=True).to_csv(
    SUPER / "high_deviation_residues.csv",
    index=False
)

print("\nSTRUCTURAL DEVIATION ANALYSIS COMPLETE")
