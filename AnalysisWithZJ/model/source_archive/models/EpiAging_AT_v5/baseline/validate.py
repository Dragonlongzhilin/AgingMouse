"""Read-only method checks and final seven-method cell acceptance."""
import argparse
import json

import pandas as pd

from common import METHODS, context, metrics_from_predictions, sha, write_json
from evaluate_test_once import completed
from validate_splits import validate_cell


def validate_method(ctx, method):
    assert method in METHODS
    split = validate_cell(ctx, check_dataset=False)
    summary = ctx.method_root(method) / "summary"
    receipt = json.loads((summary / "validation.json").read_text())
    assert receipt["status"] == "passed" and receipt["celltype"] == ctx.cell
    assert receipt["method"] == method and receipt["genes"] == split["genes"]
    assert receipt["oof_sha256"] == sha(summary / "test_oof_predictions.tsv.gz")
    assert receipt["pooled_metrics_sha256"] == sha(summary / "pooled_metrics.json")
    oof = pd.read_csv(summary / "test_oof_predictions.tsv.gz", sep="\t")
    assert len(oof) == split["genes"] and oof.gene_id.is_unique
    for fold in range(1, 6):
        assert completed(ctx, method, fold)
        assert receipt["receipt_sha256"][f"fold_{fold:02d}"] == sha(
            ctx.fold_root(method, fold) / "test_evaluation_receipt.json")
        part = oof[oof.fold == fold]
        expected = ctx.role(fold, "test")
        assert part.gene_id.tolist() == expected.gene_id.tolist()
        assert part.true_label.tolist() == expected.label.tolist()
    actual = metrics_from_predictions(oof, str(ctx.v4_code))
    saved = json.loads((summary / "pooled_metrics.json").read_text())
    for key in ("acc", "macro_f1", "balanced_acc"):
        assert abs(actual[key] - saved[key]) < 1e-12
    comparison = ctx.root / "comparison" / method.replace("/", "_")
    paired = json.loads((comparison / "validation.json").read_text())
    assert paired["status"] == "passed" and paired["genes"] == len(oof)
    assert paired["paired_sha256"] == sha(comparison / "paired_predictions.tsv.gz")
    return dict(method=method, genes=len(oof), macro_f1=saved["macro_f1"])


def validate_cell_baselines(ctx, write_receipt=False):
    methods = [validate_method(ctx, method) for method in METHODS]
    result = dict(status="passed", celltype=ctx.cell, methods=methods,
                  method_count=len(methods), folds=5 * len(methods),
                  genes=methods[0]["genes"])
    if write_receipt:
        write_json(ctx.root / "summary" / "baseline_validation.json", result)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=METHODS)
    parser.add_argument("--write-receipt", action="store_true")
    args = parser.parse_args()
    ctx = context()
    if args.method:
        assert not args.write_receipt
        result = validate_method(ctx, args.method)
    else:
        result = validate_cell_baselines(ctx, write_receipt=args.write_receipt)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
