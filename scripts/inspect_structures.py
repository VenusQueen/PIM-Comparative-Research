from pathlib import Path
import json
from statistics import mean, median
from Bio.PDB import MMCIFParser, is_aa

ROOT = Path(__file__).resolve().parents[1]
STRUCT_DIR = ROOT / "data" / "raw" / "structures"
RESULTS_DIR = ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

FILES = {
    "PIM2": STRUCT_DIR / "PIM2_4X7Q.cif",
    "PIM3": STRUCT_DIR / "PIM3_AF_Q86V86.cif",
}

STANDARD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
    "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"
}

def summarize_structure(label, cif_path):
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure(label, str(cif_path))

    model_count = 0
    chain_summaries = []
    ligand_records = []
    atom_count = 0

    all_plddt = []

    for model in structure:
        model_count += 1
        for chain in model:
            std_residues = []
            het_residues = []
            waters = 0
            chain_atoms = 0

            for residue in chain:
                hetflag = residue.id[0].strip()
                resname = residue.resname.strip()

                residue_atoms = list(residue.get_atoms())
                chain_atoms += len(residue_atoms)
                atom_count += len(residue_atoms)

                if is_aa(residue, standard=True) or resname in STANDARD_AA:
                    seq_id = residue.id[1]
                    std_residues.append((seq_id, resname))

                    # AlphaFold mmCIF commonly stores pLDDT in B-factor
                    b_factors = [atom.bfactor for atom in residue_atoms if atom.bfactor is not None]
                    if b_factors:
                        all_plddt.append(mean(b_factors))
                elif hetflag == "W":
                    waters += 1
                else:
                    het_residues.append((resname, residue.id[1], len(residue_atoms)))
                    ligand_records.append({
                        "chain": chain.id,
                        "resname": resname,
                        "resseq": residue.id[1],
                        "atom_count": len(residue_atoms)
                    })

            chain_summary = {
                "chain_id": chain.id,
                "standard_residue_count": len(std_residues),
                "water_count": waters,
                "hetero_count": len(het_residues),
                "atom_count": chain_atoms,
            }

            if std_residues:
                positions = [x[0] for x in std_residues]
                chain_summary["min_resseq"] = min(positions)
                chain_summary["max_resseq"] = max(positions)
                chain_summary["first_five_residues"] = std_residues[:5]
                chain_summary["last_five_residues"] = std_residues[-5:]
            else:
                chain_summary["min_resseq"] = None
                chain_summary["max_resseq"] = None
                chain_summary["first_five_residues"] = []
                chain_summary["last_five_residues"] = []

            if het_residues:
                chain_summary["hetero_residues"] = het_residues[:20]
            else:
                chain_summary["hetero_residues"] = []

            chain_summaries.append(chain_summary)

    summary = {
        "label": label,
        "file": str(cif_path),
        "model_count": model_count,
        "total_atom_count": atom_count,
        "chains": chain_summaries,
        "ligands_and_other_hetero": ligand_records,
    }

    if label == "PIM3" and all_plddt:
        summary["plddt_summary"] = {
            "n_residues_with_plddt": len(all_plddt),
            "mean": round(mean(all_plddt), 3),
            "median": round(median(all_plddt), 3),
            "min": round(min(all_plddt), 3),
            "max": round(max(all_plddt), 3),
            "high_confidence_residues_ge_90": sum(x >= 90 for x in all_plddt),
            "confident_residues_70_to_89_99": sum((x >= 70 and x < 90) for x in all_plddt),
            "low_confidence_residues_lt_70": sum(x < 70 for x in all_plddt),
        }

    return summary

all_results = {}
for label, path in FILES.items():
    all_results[label] = summarize_structure(label, path)

json_path = RESULTS_DIR / "structure_qc_summary.json"
with open(json_path, "w", encoding="utf-8") as f:
    json.dump(all_results, f, indent=2)

print("Wrote:", json_path)
for label, result in all_results.items():
    print("\n==============================")
    print(label)
    print("==============================")
    print("Models:", result["model_count"])
    print("Total atoms:", result["total_atom_count"])
    print("Chains:", len(result["chains"]))
    for ch in result["chains"]:
        print(
            f"Chain {ch['chain_id']}: "
            f"standard_residues={ch['standard_residue_count']}, "
            f"range={ch['min_resseq']}..{ch['max_resseq']}, "
            f"waters={ch['water_count']}, "
            f"hetero={ch['hetero_count']}, "
            f"atoms={ch['atom_count']}"
        )
        if ch["hetero_residues"]:
            print("  Hetero examples:", ch["hetero_residues"][:10])

    hetero_names = sorted(set(x["resname"] for x in result["ligands_and_other_hetero"]))
    print("Unique hetero residue names:", hetero_names)

    if "plddt_summary" in result:
        print("pLDDT summary:", result["plddt_summary"])
