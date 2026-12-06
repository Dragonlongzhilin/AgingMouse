"""Check the independent V5 Top30 folds, checkpoints, prediction receipts and scalers.

Dependencies: NumPy, pandas, PyTorch, scikit-learn, and the archived V4 scaler code.
Inputs: frozen V5 Top30 cohorts, splits, checkpoints, and test-prediction receipts.
Output: results/validation/model_inputs/v5_top30_receipts.tsv.
Pass --rebuild-splits CELLTYPE to also check the selected cell type's five nested splits
and training-only scalers using its frozen V3 gene dataset.
"""

import argparse
import hashlib
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.model_selection import train_test_split

# ---- Inputs, settings, and outputs ----

PROJECT = Path(__file__).resolve().parents[3]
MODEL_PROJECT = PROJECT.parent / "pairtag_model"
TOP30 = MODEL_PROJECT / "output/EpiAging_AT_v5/Top30_results"
V3_OUTPUT = MODEL_PROJECT / "output/EpiAging_AT_v3_dual5fold"
REPORTS = PROJECT / "results/validation/model_inputs"
V4_ARCHIVE = PROJECT / "code/model/source_archive/models/EpiAging_AT_v4"
ROLES = ("train", "validation", "test")

# Use the fit_scalers implementation frozen with the trained model.
sys.path.insert(0, str(V4_ARCHIVE / "vendor"))
from train_eat_5fold_v3 import fit_scalers


# ---- Read the frozen tables and verify artifact hashes ----

def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def read_table(path):
    return pd.read_csv(path, sep="\t")


def check_hash(path, expected):
    digest = sha256(path)
    if digest != expected:
        raise ValueError(f"SHA256 differs from the frozen receipt: {path}")
    return digest


# ---- Check the independent test fold against its receipts and split ----

def check_test_fold(celltype, directory, fold):
    split = directory / "splits" / f"fold_{fold:02d}"
    model = directory / "full" / f"fold_{fold:02d}"
    config = read_json(split / "split_config.json")
    receipt = read_json(model / "test_evaluation_receipt.json")
    assert receipt["fold"] == fold == config["fold"]
    assert receipt["evaluation"] == "test_independent_of_checkpoint_selection"

    train_file = split / "train_gene_ids.tsv"
    check_hash(train_file, config["scaler_fit_gene_ids_sha256"])
    check_hash(split / "scaler.pkl", config["scaler_sha256"])
    checkpoint = check_hash(model / "best_model.pt", receipt["checkpoint_sha256"])
    check_hash(model / "test_metrics.json", receipt["metrics_sha256"])
    predictions = model / "test_predictions.tsv.gz"
    prediction_hash = check_hash(predictions, receipt["predictions_sha256"])

    groups = {role: read_table(split / f"{role}_gene_ids.tsv") for role in ROLES}
    all_genes = pd.concat(groups.values(), ignore_index=True)
    assert all_genes.gene_id.is_unique and all_genes.outer_fold.eq(fold).all()
    for role, frame in groups.items():
        assert frame.role.eq(role).all() and len(frame) == config["role_sizes"][role]
    predicted = read_table(predictions)
    truth = groups["test"].set_index("gene_id").label
    assert predicted.gene_id.is_unique and set(predicted.gene_id) == set(truth.index)
    np.testing.assert_array_equal(predicted.true_label.to_numpy(), truth.loc[predicted.gene_id])
    return {
        "celltype": celltype,
        "outer_fold": fold,
        "checkpoint_sha256": checkpoint,
        "predictions_sha256": prediction_hash,
        "n_test": len(truth),
        "receipt_matches": True,
    }, all_genes.gene_id, truth.index


# ---- Rebuild a cell type's nested splits and training-only scalers ----

def load_log_transformed_dataset(celltype):
    dataset_path = V3_OUTPUT / "01_processed" / celltype / "dataset.pt"
    raw = torch.load(dataset_path, map_location="cpu", weights_only=True)
    for modality in raw["modalities"].values():
        tokens = modality["tokens"].numpy()
        valid = modality["valid_mask"].numpy()
        features = np.zeros_like(tokens)
        features[valid, :2] = np.log1p(tokens[valid, :2].astype(np.float64))
        features[valid, 2:] = tokens[valid, 2:]
        modality["tokens"] = torch.from_numpy(features)
    return raw


def check_split_rebuild(celltype):
    directory = TOP30 / "run_records/top30" / celltype
    cohort = read_table(directory / "cohort/cohort.tsv")
    dataset = load_log_transformed_dataset(celltype)
    lookup = {gene: index for index, gene in enumerate(dataset["gene_ids"])}
    assert [lookup[gene] for gene in cohort.gene_id] == cohort.dataset_index.tolist()
    np.testing.assert_array_equal(
        dataset["labels"][cohort.dataset_index.tolist()].numpy(), cohort.label.to_numpy()
    )

    for fold in range(1, 6):
        split = directory / "splits" / f"fold_{fold:02d}"
        config = read_json(split / "split_config.json")
        development = cohort[cohort.fold != fold]
        training_rows, validation_rows = train_test_split(
            development.index.to_numpy(),
            test_size=config["validation_fraction_of_development"],
            stratify=development.label.to_numpy(),
            random_state=config["split_seed"],
        )
        parts = {
            "train": cohort.loc[sorted(training_rows)],
            "validation": cohort.loc[sorted(validation_rows)],
            "test": cohort[cohort.fold == fold],
        }
        for role, members in parts.items():
            expected = read_table(split / f"{role}_gene_ids.tsv")
            fields = ["gene_id", "dataset_index", "label"]
            pd.testing.assert_frame_equal(
                members[fields].reset_index(drop=True), expected[fields], check_exact=True
            )
        observed = fit_scalers(dataset, parts["train"].dataset_index.tolist(), dataset["marks"])
        with (split / "scaler.pkl").open("rb") as stream:
            expected = pickle.load(stream)
        for mark in dataset["marks"]:
            assert observed[mark]["n_valid_tokens"] == expected[mark]["n_valid_tokens"]
            for name in ("mean", "std"):
                np.testing.assert_array_equal(observed[mark][name], expected[mark][name])
    print(f"{celltype}: rebuilt all five nested splits and train-only scalers exactly")


# ---- Verify all Top30 cell types and save the receipt summary ----

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild-splits", metavar="CELLTYPE")
    args = parser.parse_args()
    torch.set_num_threads(1)
    # Read the fixed analysis cohort before checking each outer fold.
    table = read_table(TOP30 / "celltype_index.tsv")
    assert len(table) == 30 and table.celltype.is_unique

    records = []
    for celltype in table.celltype:
        directory = TOP30 / "run_records/top30" / celltype
        seen = []
        cohort = set(read_table(directory / "cohort/cohort.tsv").gene_id)
        for fold in range(1, 6):
            record, fold_cohort, test = check_test_fold(celltype, directory, fold)
            assert set(fold_cohort) == cohort
            seen.extend(test)
            records.append(record)
        assert len(seen) == len(cohort) and set(seen) == cohort

    # Check complete coverage and save one row per outer fold.
    report = pd.DataFrame(records)
    assert len(report) == 150 and report.n_test.sum() == 67_725
    REPORTS.mkdir(parents=True, exist_ok=True)
    report.to_csv(REPORTS / "v5_top30_receipts.tsv", sep="\t", index=False)
    print("Verified 150 Full checkpoints, 150 outer-test prediction receipts, and 67,725 observations")
    if args.rebuild_splits:
        check_split_rebuild(args.rebuild_splits)


if __name__ == "__main__":
    main()
