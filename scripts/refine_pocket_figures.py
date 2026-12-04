from pathlib import Path
from pymol import cmd
import pymol

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/molecular_figures"

pymol.finish_launching(["pymol", "-cq"])

cmd.load(
    str(OUT / "PIM2_extended_binding_pocket.pse")
)

# Clean overview without overlapping labels

cmd.hide("labels", "all")
cmd.set("stick_radius", 0.17)
cmd.set("antialias", 2)
cmd.set("ray_shadow", 0)
cmd.set("cartoon_transparency", 0.75, "PIM2")

cmd.png(
    str(OUT / "PIM2_extended_pocket_clean.png"),
    width=2800,
    height=2400,
    dpi=300,
    ray=1
)

print("CLEAN POCKET FIGURE PASS")

# Highlight selected chemically distinct residues

cmd.select(
    "priority_candidates",
    "variable_neighbors and resi 40+57+62+120"
)

assert cmd.count_atoms(
    "priority_candidates and name CA"
) == 4

cmd.hide("sticks", "variable_neighbors")
cmd.show("sticks", "priority_candidates")

cmd.set_color(
    "candidate_gold", [0.90, 0.65, 0.15]
)

cmd.color(
    "candidate_gold", "priority_candidates"
)

cmd.set("label_color", "black")
cmd.set("label_size", 16)
cmd.set("label_outline_color", "white")

cmd.label(
    "priority_candidates and name CA",
    "resn + resi"
)

cmd.png(
    str(OUT / "PIM2_priority_candidates.png"),
    width=2800,
    height=2400,
    dpi=300,
    ray=1
)

print("PRIORITY CANDIDATE FIGURE PASS")

cmd.save(
    str(OUT / "PIM2_priority_candidates.pse")
)

print("REFINED MOLECULAR FIGURES COMPLETE")

cmd.quit()
