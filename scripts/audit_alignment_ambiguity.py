from pathlib import Path
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
import pandas as pd
import json

ROOT = Path(__file__).resolve().parents[1]
SEQ = ROOT / "data/raw/sequences"
OUT = ROOT / "results/comparative_alignment"

pim2 = str(SeqIO.read(
    SEQ / "PIM2_Q9P1W9.fasta", "fasta"
).seq)

pim3 = str(SeqIO.read(
    SEQ / "PIM3_AF_Q86V86.fasta"
    if (SEQ / "PIM3_AF_Q86V86.fasta").exists()
    else SEQ / "PIM3_Q86V86.fasta",
    "fasta"
).seq)

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.substitution_matrix = (
    substitution_matrices.load("BLOSUM62")
)
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5

alignments = aligner.align(pim2, pim3)
count = len(alignments)

assert count == 2, (
    f"Expected two optimal alignments, found {count}"
)

maps = []

for k, aln in enumerate(alignments):

    pairs = {
        (int(i)+1, int(j)+1)
        for i, j in zip(
            aln.indices[0],
            aln.indices[1]
        )
        if i >= 0 and j >= 0
    }

    maps.append(pairs)

    (OUT / f"optimal_alignment_{k+1}.txt").write_text(
        str(aln),
        encoding="utf-8"
    )

    print(f"Alignment {k+1}")
    print("Score:", aln.score)
    print("Paired residues:", len(pairs))

stable = maps[0] & maps[1]
only_first = maps[0] - maps[1]
only_second = maps[1] - maps[0]

def make_table(pairs):

    return pd.DataFrame([
        {
            "PIM2_position": i,
            "PIM2_aa": pim2[i-1],
            "PIM3_position": j,
            "PIM3_aa": pim3[j-1],
            "identical": pim2[i-1] == pim3[j-1]
        }
        for i, j in sorted(pairs)
    ], columns=[
        "PIM2_position", "PIM2_aa",
        "PIM3_position", "PIM3_aa",
        "identical"
    ])

stable_df = make_table(stable)

stable_df.to_csv(
    OUT / "stable_residue_correspondence.csv",
    index=False
)

print("\n=== ALIGNMENT AMBIGUITY AUDIT ===")
print("Optimal alignments:", count)
print("Stable residue pairs:", len(stable))

print("\nUnique to alignment 1:")
print(make_table(only_first).to_string(index=False))

print("\nUnique to alignment 2:")
print(make_table(only_second).to_string(index=False))

ambiguity = pd.concat([
    make_table(only_first).assign(alignment=1),
    make_table(only_second).assign(alignment=2)
], ignore_index=True)

ambiguity.to_csv(
    OUT / "ambiguous_residue_correspondence.csv",
    index=False
)

summary = {
    "optimal_alignment_count": count,
    "stable_pairs": len(stable),
    "unique_to_alignment_1": len(only_first),
    "unique_to_alignment_2": len(only_second),
    "stable_identical_pairs": int(
        stable_df["identical"].sum()
    )
}

(OUT / "alignment_ambiguity_summary.json").write_text(
    json.dumps(summary, indent=2),
    encoding="utf-8"
)

print("\nALIGNMENT AMBIGUITY AUDIT COMPLETE")
