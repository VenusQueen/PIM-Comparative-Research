from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

cif = MMCIF2Dict(str(
    ROOT / "data/raw/structures/PIM2_4X7Q.cif"
))

out = ROOT / "results" / "annotation_audit"
out.mkdir(parents=True, exist_ok=True)

categories = [
    "_struct_ref.",
    "_struct_ref_seq.",
    "_struct_ref_seq_dif.",
    "_entity_poly.",
    "_pdbx_poly_seq_scheme.",
    "_pdbx_unobs_or_zero_occ_residues.",
    "_pdbx_unobs_or_zero_occ_atoms.",
    "_pdbx_audit_revision_history."
]

for prefix in categories:
    print("\n" + "=" * 55)
    print(prefix)
    print("=" * 55)

    fields = {
        key.removeprefix(prefix): value
        for key, value in cif.items()
        if key.startswith(prefix)
    }

    if not fields:
        print("Category not present")
        continue

    df = pd.DataFrame(fields)

    filename = prefix.strip("_.") + ".csv"
    df.to_csv(out / filename, index=False)

    print("Records:", len(df))
    print("Columns:", ", ".join(df.columns))

    if len(df) <= 20:
        print(df.to_string(index=False))
    else:
        print(df.head(5).to_string(index=False))

print("\nANNOTATION EXTRACTION COMPLETE")
print("Saved:", out)
