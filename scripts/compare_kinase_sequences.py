from pathlib import Path
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
import pandas as pd
import json

ROOT = Path(__file__).resolve().parents[1]
SEQ = ROOT / "data/raw/sequences"
OUT = ROOT / "results/comparative_alignment"
OUT.mkdir(parents=True, exist_ok=True)

pim2 = str(SeqIO.read(
    SEQ / "PIM2_Q9P1W9.fasta", "fasta"
).seq)

pim3 = str(SeqIO.read(
    SEQ / "PIM3_Q86V86.fasta", "fasta"
).seq)

matrix = substitution_matrices.load("BLOSUM62")

aligner = Align.PairwiseAligner()
aligner.mode = "global"
aligner.substitution_matrix = matrix
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5

alignments = aligner.align(pim2, pim3)
alignment = alignments[0]

records = []
identical = 0
positive = 0
paired = 0
gap_columns = 0

for i, j in zip(
    alignment.indices[0],
    alignment.indices[1]
):
    i, j = int(i), int(j)

    if i < 0 or j < 0:
        gap_columns += 1
        continue

    aa2 = pim2[i]
    aa3 = pim3[j]
    score = float(matrix[aa2, aa3])

    paired += 1
    identical += int(aa2 == aa3)
    positive += int(score > 0)

    records.append({
        "PIM2_position": i + 1,
        "PIM2_aa": aa2,
        "PIM3_position": j + 1,
        "PIM3_aa": aa3,
        "identical": aa2 == aa3,
        "BLOSUM62_score": score
    })

df = pd.DataFrame(records)

assert paired > 0
assert df["PIM2_position"].is_unique
assert df["PIM3_position"].is_unique

df.to_csv(
    OUT / "PIM2_PIM3_residue_correspondence.csv",
    index=False
)

summary = {
    "PIM2_length": len(pim2),
    "PIM3_length": len(pim3),
    "alignment_method": "Global pairwise BLOSUM62",
    "gap_open_score": -10,
    "gap_extend_score": -0.5,
    "alignment_score": float(alignment.score),
    "paired_residues": paired,
    "identical_residues": identical,
    "nonidentical_paired_residues": paired - identical,
    "positive_scoring_pairs": positive,
    "gap_columns": gap_columns,
    "alignment_columns": paired + gap_columns,
    "identity_percent_paired": round(
        100 * identical / paired, 3
    ),
    "identity_percent_all_columns": round(
        100 * identical / (paired + gap_columns), 3
    ),
    "positive_score_percent_paired": round(
        100 * positive / paired, 3
    ),
    "multiple_optimal_alignments": (
        alignments[1:2] != []
        if False else None
    )
}

try:
    summary["optimal_alignment_count"] = len(alignments)
except OverflowError:
    summary["optimal_alignment_count"] = "Too many to count"

summary["multiple_optimal_alignments"] = (
    summary["optimal_alignment_count"] != 1
)

(OUT / "alignment_summary.json").write_text(
    json.dumps(summary, indent=2),
    encoding="utf-8"
)

(OUT / "PIM2_PIM3_alignment.txt").write_text(
    str(alignment),
    encoding="utf-8"
)

print("\n=== PIM2 VS PIM3 SEQUENCE ALIGNMENT ===")

for key, value in summary.items():
    print(f"{key}: {value}")

print("\nCOMPARATIVE SEQUENCE ALIGNMENT COMPLETE")
print("Saved:", OUT)
