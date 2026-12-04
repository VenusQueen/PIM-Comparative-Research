from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"
FIGURES.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(
    RESULTS / "PIM3_residue_confidence.csv"
).sort_values("position")

assert len(df) == 326
assert df["position"].tolist() == list(range(1, 327))
assert df["pLDDT"].between(0, 100).all()

def confidence_color(score):
    if score >= 90:
        return "#0053D6"
    if score >= 70:
        return "#65CBF3"
    if score >= 50:
        return "#FFDB13"
    return "#FF7D45"

colors = df["pLDDT"].map(confidence_color)

fig, ax = plt.subplots(figsize=(13, 5))

ax.axhspan(90, 100, color="#0053D6", alpha=0.06)
ax.axhspan(70, 90, color="#65CBF3", alpha=0.08)
ax.axhspan(50, 70, color="#FFDB13", alpha=0.08)
ax.axhspan(0, 50, color="#FF7D45", alpha=0.08)

ax.plot(
    df["position"], df["pLDDT"],
    color="#374151", linewidth=0.8, alpha=0.7
)

ax.scatter(
    df["position"], df["pLDDT"],
    c=colors, s=14, zorder=3
)

for threshold in [50, 70, 90]:
    ax.axhline(
        threshold, linestyle="--",
        color="gray", linewidth=0.7
    )

ax.set_xlim(1, 326)
ax.set_ylim(0, 102)
ax.set_xlabel("Canonical residue position")
ax.set_ylabel("pLDDT")
ax.set_title(
    "Residue-level structural confidence of human PIM3",
    fontweight="bold", loc="left"
)

ax.text(
    0, 1.02,
    "AF-Q86V86-F1 | AlphaFold DB v6",
    transform=ax.transAxes, fontsize=9
)

ax.spines[["top", "right"]].set_visible(False)

fig.tight_layout()

fig.savefig(
    FIGURES / "PIM3_confidence_profile.png",
    dpi=300, bbox_inches="tight"
)

fig.savefig(
    FIGURES / "PIM3_confidence_profile.svg",
    bbox_inches="tight"
)

plt.close(fig)

print("\n=== PIM3 CONFIDENCE DISTRIBUTION ===")

for label, mask in [
    ("Very high (>=90)", df["pLDDT"] >= 90),
    ("Confident (70-90)", df["pLDDT"].between(
        70, 90, inclusive="left"
    )),
    ("Low (50-70)", df["pLDDT"].between(
        50, 70, inclusive="left"
    )),
    ("Very low (<50)", df["pLDDT"] < 50)
]:
    count = int(mask.sum())
    print(f"{label}: {count} ({100*count/326:.2f}%)")

low = df.loc[df["pLDDT"] < 70].copy()

low.to_csv(
    RESULTS / "PIM3_low_confidence_residues.csv",
    index=False
)

positions = low["position"].tolist()
regions = []

for pos in positions:
    if not regions or pos != regions[-1][-1] + 1:
        regions.append([pos])
    else:
        regions[-1].append(pos)

print("\n=== LOW CONFIDENCE REGIONS ===")
for region in regions:
    print(
        f"Residues {region[0]}-{region[-1]}: "
        f"{len(region)} residues"
    )

print("\nFIGURE GENERATION COMPLETE")
print("PNG, SVG and low-confidence CSV saved.")
