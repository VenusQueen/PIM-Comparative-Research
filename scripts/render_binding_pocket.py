from pathlib import Path
from pymol import cmd
import pymol

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/molecular_figures"

pymol.finish_launching(["pymol", "-cq"])

cmd.load(
    str(OUT / "PIM2_PIM3_superposition.pse")
)

# Hide low-confidence terminal regions from display.
# Original atomic coordinates remain unchanged.

cmd.hide(
    "everything",
    "PIM3 and (resi 1-32 or resi 297-326)"
)

cmd.orient("PIM2 and polymer.protein")
cmd.zoom("PIM2 and polymer.protein", 5)

cmd.png(
    str(OUT / "PIM2_PIM3_kinase_core.png"),
    width=2400,
    height=2000,
    dpi=300,
    ray=1
)

print("KINASE CORE FIGURE PASS")

# Conserved experimental contact shell

first_shell = (
    "38+39+43+46+59+61+83+100+116+117+"
    "118+119+122+123+124+167+168+170+181+182"
)

cmd.select(
    "conserved_contacts",
    f"PIM2 and chain B and polymer.protein "
    f"and resi {first_shell}"
)

assert cmd.count_atoms(
    "conserved_contacts and name CA"
) == 20

cmd.hide("everything", "PIM3")

cmd.set(
    "cartoon_transparency", 0.65,
    "PIM2"
)

cmd.set_color(
    "contact_green", [0.18, 0.65, 0.46]
)

cmd.show("sticks", "conserved_contacts")
cmd.color("contact_green", "conserved_contacts")

cmd.show("sticks", "ligand")
cmd.color("ligand_orange", "ligand")

cmd.orient("ligand or conserved_contacts")
cmd.zoom("ligand or conserved_contacts", 4)

cmd.png(
    str(OUT / "PIM2_conserved_contact_shell.png"),
    width=2400,
    height=2000,
    dpi=300,
    ray=1
)

print("CONSERVED CONTACT SHELL FIGURE PASS")

# Nonconserved outer-shell residues

outer_shell = "40+120+169+171+60+47+37+63+57+62"

cmd.select(
    "variable_neighbors",
    f"PIM2 and chain B and polymer.protein "
    f"and resi {outer_shell}"
)

assert cmd.count_atoms(
    "variable_neighbors and name CA"
) == 10

cmd.set_color(
    "variable_gold", [0.90, 0.65, 0.15]
)

cmd.show("sticks", "variable_neighbors")
cmd.color("variable_gold", "variable_neighbors")

cmd.set("label_color", "black")
cmd.set("label_size", 19)

cmd.label(
    "variable_neighbors and name CA",
    "resn + resi"
)

cmd.orient(
    "ligand or conserved_contacts or variable_neighbors"
)

cmd.zoom(
    "ligand or conserved_contacts or variable_neighbors",
    5
)

cmd.png(
    str(OUT / "PIM2_extended_binding_pocket.png"),
    width=2800,
    height=2400,
    dpi=300,
    ray=1
)

cmd.save(
    str(OUT / "PIM2_extended_binding_pocket.pse")
)

print("EXTENDED BINDING POCKET FIGURE PASS")

print("\nALL MOLECULAR FIGURES COMPLETE")

cmd.quit()
