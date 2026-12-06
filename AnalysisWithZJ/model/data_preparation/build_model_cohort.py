"""Rebuild the V4 cohort and outer fold IDs inherited by EpiAging-AT V5.

Dependencies: NumPy, pandas, PyTorch, and scikit-learn.
Input argument: CELLTYPE from the frozen V5 Top30 registry.
Inputs: frozen V5 source hashes, V4 RNA statistics, and the V3 gene dataset.
Output: results/validation/model_inputs/CELLTYPE/rebuilt_cohort.tsv.
"""

import argparse
from pathlib import Path
from random import Random

import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import StratifiedKFold

# ---- Inputs, settings, and outputs ----

PROJECT = Path(__file__).resolve().parents[3]
MODEL = PROJECT.parent / "pairtag_model"
DATASETS = MODEL / "output/EpiAging_AT_v3_dual5fold/01_processed"
RUNS = MODEL / "output/EpiAging_AT_v5/Top30_results/run_records/top30"
RESULTS = PROJECT / "results/validation/model_inputs"
SEED = 42
FOLDS = 5
FDR_CUTOFF = 0.05
LOGFC_CUTOFF = 0.3


# ---- Read the cohort reference and align RNA statistics to dataset genes ----

def load_inputs(celltype):
    manifest = pd.read_csv(RUNS / celltype / "manifest/source_hashes.tsv", sep="\t")
    cohort_paths = manifest.loc[manifest.role == "v4_cohort", "path"].tolist()
    if len(cohort_paths) != 1:
        raise ValueError(f"Expected one frozen V4 cohort path for {celltype}")
    cohort_source = Path(cohort_paths[0])
    stats = pd.read_csv(
        cohort_source.with_name("rna_statistics.tsv"), sep="\t", float_precision="round_trip"
    ).set_index("gene_id", verify_integrity=True)
    dataset = torch.load(DATASETS / celltype / "dataset.pt", map_location="cpu", weights_only=True)
    stats = stats.loc[dataset["gene_ids"]].reset_index()
    assert np.isfinite(stats[["fdr", "PValue", "logFC"]]).to_numpy().all()
    return stats, dataset["labels"].numpy(), cohort_source


# ---- Select stable genes and assign stratified outer folds ----

def select_cohort(stats):
    stable = stats.loc[stats.label == 0].sort_values(
        ["fdr", "PValue", "abs_logFC", "gene_id"], ascending=[False, False, True, True]
    )
    stable_pool = stable.iloc[: len(stable) // 2].gene_id.tolist()
    n_differential = int((stats.label != 0).sum())
    target_stable = round(n_differential * 0.5)
    if target_stable < len(stable_pool):
        retained_stable = Random(SEED).sample(stable_pool, target_stable)
    else:
        retained_stable = stable_pool

    sampling_order = {gene: index for index, gene in enumerate(retained_stable)}
    selected = stats.loc[stats.gene_id.isin(retained_stable) | (stats.label != 0)]
    selected = selected.sort_values("gene_id").reset_index(drop=True)
    selected["selection_reason"] = np.where(selected.label == 0, "least_significant_half_seed42", "all_DEG")
    selected["sampling_order"] = selected.gene_id.map(sampling_order).astype("Int64")
    assert set(selected.label) == {0, 1, 2} and selected.label.value_counts().min() >= FOLDS

    outer_cv = StratifiedKFold(FOLDS, shuffle=True, random_state=SEED)
    selected["fold"] = 0
    for fold, (_, test_rows) in enumerate(outer_cv.split(selected, selected.label), start=1):
        selected.loc[test_rows, "fold"] = fold
    return selected


# ---- Recompute labels, verify the frozen cohort, and save ----

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("celltype", help="V5 Top30 cell type ID")
    args = parser.parse_args()
    stats, accepted_labels, cohort_source = load_inputs(args.celltype)

    # Apply the frozen class thresholds and check the labels.
    significant = stats.fdr < FDR_CUTOFF
    up = significant & (stats.logFC > LOGFC_CUTOFF)
    down = significant & (stats.logFC < -LOGFC_CUTOFF)
    stats["label"] = np.select([up, down], [1, 2], default=0)
    np.testing.assert_array_equal(stats.label.to_numpy(), accepted_labels)
    stats["dataset_index"] = np.arange(len(stats), dtype=np.int64)
    stats["abs_logFC"] = stats.logFC.abs()

    # Check the selected genes and their outer-fold IDs against the original cohort.
    selected = select_cohort(stats)
    frozen = pd.read_csv(cohort_source, sep="\t", float_precision="round_trip")
    frozen["sampling_order"] = frozen["sampling_order"].astype("Int64")
    pd.testing.assert_frame_equal(selected, frozen, check_exact=True)

    # Save the verified cohort in the selected cell-type directory.
    output = RESULTS / args.celltype
    output.mkdir(parents=True, exist_ok=True)
    selected.to_csv(output / "rebuilt_cohort.tsv", sep="\t", index=False)
    print(f"{args.celltype}: selected genes and all outer fold IDs match the frozen {len(selected):,}-gene cohort")


if __name__ == "__main__":
    main()
