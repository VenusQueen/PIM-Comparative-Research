from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
PHARM = ROOT / "results/pharmacology"
ML = ROOT / "results/machine_learning"

original = SCRIPTS / "run_PIM_QSAR_001.py"
revised = SCRIPTS / "run_PIM_QSAR_002.py"

assert original.is_file()

source = original.read_text(encoding="utf-8-sig")

# Preserve the original experiment.

source = source.replace(
    "PIM_QSAR_001",
    "PIM_QSAR_002"
)

source = source.replace(
    "PIM-QSAR EXPERIMENT 001",
    "PIM-QSAR EXPERIMENT 002"
)

source = source.replace(
    "AP001_scaffold_split_audit.csv",
    "AP001_connectivity_aware_split_audit.csv"
)

source = source.replace(
    'groups = ap["scaffold_group"].to_numpy()',
    '''groups = audit.set_index(
    "molecule_chembl_id"
).loc[
    ap["molecule_chembl_id"],
    "validation_group"
].to_numpy()'''
)

# Representation-aware randomized grouping.
# This keeps identical connectivity or fingerprint
# representations together without requiring
# entire scaffold families to stay together.

start = source.index("splits = {")
end = source.index("targets = [", start)

replacement = '''
parent = list(range(len(ap)))

def find(i):
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i

def union(i, j):
    a, b = find(i), find(j)
    if a != b:
        parent[max(a, b)] = min(a, b)

representation = audit.set_index(
    "molecule_chembl_id"
).loc[
    ap["molecule_chembl_id"]
].reset_index()

for column in [
    "connectivity_block",
    "fingerprint_hash"
]:
    for _, subset in representation.groupby(column):
        indices = subset.index.tolist()
        for j in indices[1:]:
            union(indices[0], j)

random_groups = np.array([
    find(i) for i in range(len(ap))
])

unique_groups = np.unique(random_groups)

rng = np.random.default_rng(SEED)
rng.shuffle(unique_groups)

group_members = {
    g: np.flatnonzero(random_groups == g)
    for g in unique_groups
}

fold_members = [[] for _ in range(5)]

for g in unique_groups:

    smallest = min(
        range(5),
        key=lambda k: len(fold_members[k])
    )

    fold_members[smallest].extend(
        group_members[g].tolist()
    )

random_splits = []

for members in fold_members:

    test = np.array(sorted(members), dtype=int)

    train = np.setdiff1d(
        np.arange(len(ap)), test
    )

    random_splits.append((train, test))

splits = {
    "random": random_splits,
    "scaffold": scaffold_splits
}

# Verify representation separation for both
# experimental validation strategies.

split_records = []

for strategy, fold_list in splits.items():

    coverage = np.zeros(len(ap), dtype=int)

    for fold, (train, test) in enumerate(
        fold_list, start=1
    ):

        coverage[test] += 1

        for column in [
            "connectivity_block",
            "fingerprint_hash"
        ]:

            overlap = (
                set(representation.iloc[train][column])
                & set(representation.iloc[test][column])
            )

            assert not overlap

        if strategy == "scaffold":

            assert not (
                set(groups[train])
                & set(groups[test])
            )

        for i in test:

            split_records.append({
                "molecule_chembl_id":
                    ap.loc[i, "molecule_chembl_id"],
                "validation": strategy,
                "test_fold": fold,
                "validation_group": groups[i],
                "representation_group":
                    random_groups[i]
            })

    assert np.all(coverage == 1)

pd.DataFrame(split_records).to_csv(
    OUT / "validation_assignments.csv",
    index=False
)

print("Revised validation integrity: PASSED")

'''

source = (
    source[:start]
    + replacement
    + source[end:]
)

source = source.replace(
    '"random_5fold"',
    '"representation_grouped_random_5fold"'
)

source = source.replace(
    '"audited_scaffold_5fold"',
    '"connectivity_aware_scaffold_5fold"'
)

assert "PIM_QSAR_001" not in source
assert "AP001_connectivity_aware_split_audit.csv" in source
assert "representation_grouped_random_5fold" in source
assert "Revised validation integrity: PASSED" in source

compile(source, str(revised), "exec")

revised.write_text(
    source,
    encoding="utf-8"
)

print("\n=== EXPERIMENT 002 PREPARATION ===")
print("Original experiment preserved:", original.name)
print("Revised experiment created:", revised.name)
print("Python syntax validation: PASSED")
print("EXPERIMENT 002 SCRIPT READY")
