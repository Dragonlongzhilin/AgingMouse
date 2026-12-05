"""Build five-fold outer-test OOF and a reproducible per-cell method summary."""
import argparse
import json

import pandas as pd

from common import (METHODS, context, metrics_from_predictions, require_signature,
                    sha, write_json, write_tsv)
from evaluate_test_once import completed
from validate_splits import validate_cell


def summarize(ctx, method):
    assert method in METHODS
    split_check = validate_cell(ctx, check_dataset=False)
    parts, rows = [], []
    for fold in range(1, 6):
        assert completed(ctx, method, fold)
        require_signature(ctx, method, fold)
        out = ctx.fold_root(method, fold)
        predictions_path = out / "test_predictions.tsv.gz"
        frame = pd.read_csv(predictions_path, sep="\t")
        expected = ctx.role(fold, "test")
        assert frame.gene_id.tolist() == expected.gene_id.tolist()
        assert frame.true_label.tolist() == expected.label.tolist()
        assert frame.fold.eq(fold).all()
        metrics = metrics_from_predictions(frame, str(ctx.v4_code))
        saved = json.loads((out / "test_metrics.json").read_text())
        for key in ("acc", "macro_f1", "balanced_acc"):
            assert abs(metrics[key] - saved[key]) < 1e-12
        rows.append(dict(celltype=ctx.cell, method=method, fold=fold, n=len(frame),
                         acc=metrics["acc"], macro_f1=metrics["macro_f1"],
                         balanced_acc=metrics["balanced_acc"],
                         validation_macro_f1=json.loads(
                             (out / "validation_metrics.json").read_text())["macro_f1"]))
        parts.append(frame)
    oof = pd.concat(parts, ignore_index=True)
    cohort = pd.read_csv(ctx.cohort, sep="\t")
    assert len(oof) == len(cohort) and oof.gene_id.is_unique
    assert set(oof.gene_id) == set(cohort.gene_id)
    pooled = metrics_from_predictions(oof, str(ctx.v4_code))
    summary = ctx.method_root(method) / "summary"
    write_tsv(summary / "test_oof_predictions.tsv.gz", oof)
    write_tsv(summary / "fold_summary.tsv", pd.DataFrame(rows))
    write_json(summary / "pooled_metrics.json", pooled)
    receipt_hashes = {f"fold_{fold:02d}": sha(ctx.fold_root(
        method, fold) / "test_evaluation_receipt.json") for fold in range(1, 6)}
    validation = dict(status="passed", celltype=ctx.cell, method=method,
                      genes=len(oof), folds=5, split_check=split_check,
                      receipt_sha256=receipt_hashes,
                      oof_sha256=sha(summary / "test_oof_predictions.tsv.gz"),
                      pooled_metrics_sha256=sha(summary / "pooled_metrics.json"))
    write_json(summary / "validation.json", validation)
    return validation


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=METHODS, required=True)
    args = parser.parse_args()
    print(json.dumps(summarize(context(), args.method), sort_keys=True))


if __name__ == "__main__":
    main()
