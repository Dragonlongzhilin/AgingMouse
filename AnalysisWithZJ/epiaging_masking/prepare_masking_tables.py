"""Rebuild the manuscript masking inputs from frozen Top30 test predictions.

Use NumPy and pandas with the Full and masked prediction records. The plotting
tables hold class F1 differences and selected gene probabilities, and the
validation outputs record source hashes and comparisons with the prior plots.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


# ---- Project paths and analysis parameters ----
ORGANIZATION = Path(__file__).resolve().parents[2]
# Keep the source path used in the prediction receipts when staged separately.
MODEL_PROJECT = Path("/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model")
TOP30 = MODEL_PROJECT / "output/EpiAging_AT_v5/Top30_results"
TABLES = ORGANIZATION / "results/tables/epiaging_masking"
VALIDATION = ORGANIZATION / "results/validation"
CELLTYPE_INDEX = TOP30 / "celltype_index.tsv"
CLASS_F1_TABLE = TABLES / "class_f1_decrease.tsv"
SELECTED_GENE_TABLE = TABLES / "selected_gene_probability_delta.tsv"
INPUT_HASHES = VALIDATION / "epiaging_masking_input_hashes.tsv"
VALIDATION_REPORT = VALIDATION / "epiaging_masking.json"
HISTORICAL_LOG = MODEL_PROJECT / "logs/v5_correct_test_genes_histone_contributions/masking_plotting.log"
HISTORICAL_BAT = (
    TOP30 / "summary/gene_contributions/masking/probability_delta/correct_test_genes/tables/per_gene"
    / "v5_bat_Brown_adipocytes_correct_test_genes_masking_probability_delta.tsv"
)
MARKS = ("H3K36me3", "H3K27ac", "H3K4me1", "H3K4me3", "H3K27me3", "H3K9me3")
CLASS_NAMES = ("unchanged", "up", "down")
PROBABILITIES = ["prob_" + name for name in CLASS_NAMES]
KEYS = ["gene_id", "fold", "true_label"]
TARGETS = {
    "bat_Brown_adipocytes": ("Foxo1", [1088, 1676, 1103]),
    "liver_Hepatocytes": ("Mup17", [691, 1172, 773]),
}
TOLERANCE = 1e-12


# ---- Read and validate frozen predictions ----
def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def read_predictions(path):
    data = pd.read_csv(path, sep="\t", dtype={"gene_id": str}, float_precision="round_trip")
    probabilities = data[PROBABILITIES].to_numpy(float)
    assert data.gene_id.is_unique and data[KEYS].notna().all().all(), path
    assert data.true_label.isin(range(3)).all() and data.fold.isin(range(1, 6)).all(), path
    assert np.isfinite(probabilities).all() and ((probabilities >= 0) & (probabilities <= 1)).all(), path
    assert np.allclose(probabilities.sum(axis=1), 1, atol=1e-6, rtol=0), path
    assert np.array_equal(probabilities.argmax(axis=1), data.pred_label), path
    return data


def confusion(data):
    return np.bincount(data.true_label * 3 + data.pred_label, minlength=9).reshape(3, 3)


def class_f1(matrix, label):
    denominator = matrix[label].sum() + matrix[:, label].sum()
    return 2 * matrix[label, label] / denominator if denominator else 0.0


def read_full(root, input_ledger):
    summary = root / "summary"
    if not (summary / "pooled_metrics.json").exists():
        summary = root / "full_summary"
    pooled_path = summary / "test_oof_predictions.tsv.gz"
    metrics_path = summary / "pooled_metrics.json"
    predictions = read_predictions(pooled_path)
    metrics = json.loads(metrics_path.read_text())["v5"]
    input_ledger.extend(("full_summary", str(path), digest(path)) for path in (pooled_path, metrics_path))
    assert np.array_equal(confusion(predictions), metrics["confusion_matrix"]), root

    columns = KEYS + ["pred_label"] + PROBABILITIES
    for fold in range(1, 6):
        folder = root / "full" / f"fold_{fold:02d}"
        receipt_path = folder / "test_evaluation_receipt.json"
        prediction_path = folder / "test_predictions.tsv.gz"
        receipt = json.loads(receipt_path.read_text())
        prediction_sha = digest(prediction_path)
        assert prediction_sha == receipt["predictions_sha256"], prediction_path
        input_ledger.extend([
            ("full_receipt", str(receipt_path), digest(receipt_path)),
            ("full_predictions", str(prediction_path), prediction_sha),
        ])
        test = read_predictions(prediction_path)
        pooled = predictions.loc[predictions.fold.eq(fold), columns]
        assert len(test) == len(pooled), prediction_path
        aligned = test.set_index("gene_id").loc[pooled.gene_id].reset_index()
        assert aligned[columns].equals(pooled.reset_index(drop=True)), prediction_path
    return predictions, metrics


def read_masked(root, mark, full_predictions, saved_method, input_ledger):
    parts = []
    for fold in range(1, 6):
        fold_name = f"fold_{fold:02d}"
        folder = root / "masking" / mark / fold_name
        receipt_path = folder / "test_evaluation_receipt.json"
        prediction_path = folder / "test_predictions.tsv.gz"
        receipt_sha = digest(receipt_path)
        receipt = json.loads(receipt_path.read_text())
        prediction_sha = digest(prediction_path)
        assert receipt_sha == saved_method["test_receipt_sha256"][fold_name], receipt_path
        assert prediction_sha == receipt["predictions_sha256"], prediction_path
        input_ledger.extend([
            ("masking_receipt", str(receipt_path), receipt_sha),
            ("masking_predictions", str(prediction_path), prediction_sha),
        ])
        predictions = read_predictions(prediction_path)
        expected = full_predictions.loc[full_predictions.fold.eq(fold), KEYS]
        assert len(predictions) == len(expected), prediction_path
        matched = predictions.set_index("gene_id").loc[expected.gene_id].reset_index()
        assert matched[KEYS].reset_index(drop=True).equals(expected.reset_index(drop=True)), prediction_path
        parts.append(matched)
    combined = pd.concat(parts, ignore_index=True)
    assert combined.gene_id.is_unique and len(combined) == len(full_predictions), root / mark
    assert np.array_equal(confusion(combined), saved_method["pooled_metrics"]["confusion_matrix"]), root / mark
    return combined


# ---- Prepare class F1 and per-gene probability differences ----
def compare_methods(celltype, rank, input_ledger):
    root = TOP30 / "celltypes" / celltype
    full, full_metrics = read_full(root, input_ledger)
    masking = json.loads((root / "masking/validation.json").read_text())
    assert masking["status"] == "passed" and masking["genes"] == len(full), root
    saved_methods = {method["method"].split("/")[-1]: method for method in masking["methods"]}
    assert set(saved_methods) == set(MARKS), root
    assert full_metrics["n_samples"] == len(full), root
    full_counts = confusion(full)
    correct = None
    if celltype in TARGETS:
        correct = full.loc[full.true_label.eq(full.pred_label), KEYS + PROBABILITIES].copy()
        correct["full_p_true"] = correct[PROBABILITIES].to_numpy()[np.arange(len(correct)), correct.true_label]
        correct = correct.sort_values(
            ["true_label", "full_p_true", "gene_id"], ascending=[True, False, True], kind="stable"
        ).reset_index(drop=True)
        correct["row_index"] = np.arange(1, len(correct) + 1)
        correct["celltype"] = celltype

    f1_rows = []
    for mark in MARKS:
        saved_method = saved_methods[mark]
        masked = read_masked(root, mark, full, saved_method, input_ledger)
        masked_counts = confusion(masked)
        for label in (1, 2):
            name = CLASS_NAMES[label]
            full_f1 = class_f1(full_counts, label)
            masked_f1 = class_f1(masked_counts, label)
            assert abs(full_f1 - full_metrics[name + "_f1"]) < TOLERANCE, (celltype, name)
            assert abs(masked_f1 - saved_method["pooled_metrics"][name + "_f1"]) < TOLERANCE, (celltype, mark, name)
            f1_rows.append(
                dict(celltype=celltype, rank=rank, mark=mark, label=name, test_genes=len(full),
                     full_f1=full_f1, masked_f1=masked_f1, delta_pp=100 * (full_f1 - masked_f1))
            )
        if correct is not None:
            aligned = masked.set_index("gene_id").loc[correct.gene_id]
            probability = aligned[PROBABILITIES].to_numpy()[np.arange(len(correct)), correct.true_label]
            correct[f"masked_{mark}"] = probability
            correct[f"delta_{mark}"] = correct.full_p_true.to_numpy() - probability
    return f1_rows, correct


# ---- Compare against the values and row orders used for the original figures ----
def check_heatmaps(frames, records):
    bat_log = [record for record in records if record["event"] == "masking_cd_inputs_and_statistics"][-1]
    liver_log = [record for record in records if record["event"] == "single_heatmap_inputs"
                 and record["cell"] == "liver_Hepatocytes"][-1]
    delta_columns = [f"delta_{mark}" for mark in MARKS]
    bat = frames["bat_Brown_adipocytes"]
    liver = frames["liver_Hepatocytes"]
    bat_order = [row["gene_id"] for row in bat_log["row_order"] if row["tissue"] == "BAT"]
    assert bat.gene_id.tolist() == bat_order
    assert liver.gene_id.tolist() == liver_log["row_order"]

    baseline_bat = pd.read_csv(HISTORICAL_BAT, sep="\t", dtype={"gene_id": str}, float_precision="round_trip")
    assert bat.gene_id.tolist() == baseline_bat.gene_id.tolist()
    bat_reference = baseline_bat[["delta_prob_true_" + mark for mark in MARKS]].to_numpy()
    bat_error = np.max(np.abs(bat[delta_columns].to_numpy() - bat_reference))
    assert bat_error < TOLERANCE

    liver_means = liver.groupby("true_label", sort=True)[delta_columns].mean().to_numpy()
    liver_error = np.max(np.abs(liver_means - np.asarray(liver_log["raw_class_means"])))
    assert liver_error < TOLERANCE
    assert (liver[delta_columns].abs().to_numpy() > 0.4).sum() == liver_log["saturated_entries"]
    return float(bat_error), float(liver_error)


def check_selected_genes(frames, records):
    baseline = {
        (row["cell"], row["gene"]): row
        for record in records if record["event"] == "selected_gene_masking_barplots_inputs"
        for row in record["targets"]
    }
    selected = []
    for celltype, (gene, counts) in TARGETS.items():
        data = frames[celltype]
        assert data.groupby("true_label", sort=True).size().tolist() == counts
        candidates = data.loc[data.gene_id.eq(gene)]
        assert len(candidates) == 1
        row = candidates.iloc[0]
        saved = baseline[celltype, gene]
        assert row.fold == saved["fold"] and row.row_index == saved["heatmap_row_index"]
        assert abs(row.full_p_true - saved["full_p_true"]) < TOLERANCE
        for mark in MARKS:
            delta = row[f"delta_{mark}"]
            masked = row[f"masked_{mark}"]
            assert abs(delta - saved["delta_p_true"][mark]) < TOLERANCE
            assert abs(masked - saved["masked_p_true"][mark]) < TOLERANCE
            selected.append(dict(celltype=celltype, gene=gene, mark=mark, fold=int(row.fold),
                                 full_p_true=row.full_p_true, masked_p_true=masked, delta_p_true=delta))
    return selected


# ---- Calculate, validate, and export the Top30 results ----
def main():
    # Read the index and calculate the Full-versus-masked differences.
    celltypes = pd.read_csv(CELLTYPE_INDEX, sep="\t").sort_values("rank")
    assert celltypes["rank"].tolist() == list(range(1, 31)) and celltypes.celltype.is_unique
    rows, frames, ledger = [], {}, []
    for row in celltypes.itertuples(index=False):
        class_rows, correct = compare_methods(row.celltype, row.rank, ledger)
        rows.extend(class_rows)
        if correct is not None:
            frames[row.celltype] = correct
    f1 = pd.DataFrame(rows)
    assert len(f1) == 360 and not f1.duplicated(["celltype", "mark", "label"]).any()
    assert f1.groupby(["mark", "label"]).size().eq(30).all()

    # Verify the heatmap order and selected-gene values.
    records = [json.loads(line) for line in HISTORICAL_LOG.read_text().splitlines() if line.startswith("{")]
    bat_error, liver_error = check_heatmaps(frames, records)
    selected = check_selected_genes(frames, records)

    # Save the plotting tables and their input checks.
    f1.to_csv(CLASS_F1_TABLE, sep="\t", index=False)
    for celltype, data in frames.items():
        data.to_csv(TABLES / f"{celltype}_probability_delta.tsv", sep="\t", index=False)
    pd.DataFrame(selected).to_csv(SELECTED_GENE_TABLE, sep="\t", index=False)
    pd.DataFrame(ledger, columns=["role", "path", "sha256"]).to_csv(
        INPUT_HASHES, sep="\t", index=False
    )
    audit = {
        "status": "passed", "cells": len(celltypes), "f1_rows": len(f1),
        "full_folds": sum(role == "full_predictions" for role, _, _ in ledger),
        "masked_folds": sum(role == "masking_predictions" for role, _, _ in ledger),
        "counts_by_true_class": {cell: count for cell, (_, count) in TARGETS.items()},
        "bat_historical_max_absolute_error": bat_error,
        "liver_historical_mean_max_absolute_error": liver_error,
        "historical_heatmap_row_orders_match": True, "selected_gene_delta_values_checked": len(selected),
    }
    VALIDATION_REPORT.write_text(json.dumps(audit, indent=2) + "\n")
    print("Verified 360 F1 differences, 150 Full and 900 masked test folds, both heatmap row orders, and all selected gene values.")


if __name__ == "__main__":
    main()
