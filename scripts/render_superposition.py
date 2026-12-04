from pathlib import Path
from pymol import cmd
import pymol

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "molecular_figures"
OUT.mkdir(parents=True, exist_ok=True)

pymol.finish_launching(["pymol", "-cq"])

cmd.reinitialize()

cmd.load(
    str(ROOT / "data/raw/structures/PIM2_4X7Q.cif"),
    "PIM2"
)

cmd.load(
    str(
        RESULTS / "structural_superposition"
        / "PIM3_aligned_to_PIM2_B_plddt_0.cif"
    ),
    "PIM3"
)

cmd.remove("PIM2 and not chain B")
cmd.remove("solvent")

cmd.select("ligand", "PIM2 and resn 3YR")

assert cmd.count_atoms("ligand") == 28
assert cmd.count_atoms("PIM2 and polymer.protein") > 0
assert cmd.count_atoms("PIM3 and polymer.protein") > 0

cmd.hide("everything", "all")

cmd.set_color("pim2_blue", [0.20, 0.52, 0.70])
cmd.set_color("pim3_purple", [0.59, 0.40, 0.78])
cmd.set_color("ligand_orange", [0.95, 0.55, 0.12])

cmd.show("cartoon", "PIM2 and polymer.protein")
cmd.show("cartoon", "PIM3 and polymer.protein")

cmd.color("pim2_blue", "PIM2")
cmd.color("pim3_purple", "PIM3")

cmd.show("sticks", "ligand")
cmd.color("ligand_orange", "ligand")

cmd.set("stick_radius", 0.22)
cmd.set("cartoon_transparency", 0.25, "PIM3")

cmd.bg_color("white")
cmd.set("ray_opaque_background", 1)
cmd.set("antialias", 2)
cmd.set("ray_shadow", 0)
cmd.set("orthoscopic", 1)
cmd.set("depth_cue", 0)

cmd.orient("PIM2 and polymer.protein")
cmd.zoom("PIM2 and polymer.protein", 5)

cmd.save(
    str(OUT / "PIM2_PIM3_superposition.pse")
)

cmd.png(
    str(OUT / "PIM2_PIM3_superposition.png"),
    width=2400,
    height=2000,
    dpi=300,
    ray=1
)

print("MOLECULAR SUPERPOSITION FIGURE COMPLETE")
print("Saved:", OUT)

cmd.quit()
