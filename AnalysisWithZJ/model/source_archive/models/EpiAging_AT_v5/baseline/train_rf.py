"""Train fixed V4 Random Forests on V5 inner train; validate without tuning."""
import argparse
import json
import os
from datetime import datetime, timezone

import joblib
import numpy as np
from sklearn.ensemble import RandomForestClassifier

from common import (context, indices, load_dataset, predictions, require_signature,
                    setup, sha, signature, v4_common, write_json, write_tsv)
from rf_features import features
from validate_splits import validate_cell


def train(ctx, folds=range(1, 6)):
    setup(ctx)
    validate_cell(ctx, check_dataset=False)
    v4 = v4_common(str(ctx.v4_code))
    obj = load_dataset(str(ctx.dataset), str(ctx.v4_code), str(ctx.schema))
    matrix, names = features(obj, ctx.v4_code)
    method = "rf_full"
    config = dict(protocol="nested_outer_test_inner_validation_v5",
                  method=method, feature_names=names,
                  preprocessing="V4 per-bin log1p before statistics; ddof0; no z-score",
                  parameters=v4.RF_PARAMS, model_source_sha256=sha(ctx.v4_code / "train_rf.py"))
    write_json(ctx.method_root(method) / "config.json", config)
    for fold in folds:
        out = ctx.fold_root(method, fold)
        sig = signature(ctx, method, fold)
        write_json(out / "signature.json", sig)
        if (out / "validation_metrics.json").exists():
            require_signature(ctx, method, fold)
            saved = json.loads((out / "validation_metrics.json").read_text())
            assert sha(out / "model.joblib") == saved["model_sha256"]
            assert sha(out / "validation_predictions.tsv.gz") == saved["validation_predictions_sha256"]
            continue
        assert not (out / "model.joblib").exists(), f"Partial RF fold needs review: {out}"
        train_idx = indices(ctx, fold, "train")
        val_idx = indices(ctx, fold, "validation")
        model = RandomForestClassifier(**v4.RF_PARAMS, random_state=42 + fold - 1)
        model.fit(matrix[train_idx], obj["labels"][train_idx].numpy())
        assert model.classes_.tolist() == [0, 1, 2]
        tmp = out / f".model.joblib.{os.getpid()}.tmp"
        joblib.dump(model, tmp, compress=3)
        tmp.replace(out / "model.joblib")
        probabilities = model.predict_proba(matrix[val_idx])
        val = predictions(ctx, fold, ctx.role(fold, "validation").gene_id.tolist(),
                          probabilities, "validation")
        write_tsv(out / "validation_predictions.tsv.gz", val)
        scores = v4.core.evaluate_predictions(
            val.true_label.to_numpy(), val.pred_label.to_numpy(), probabilities)
        scores.update(protocol="nested_outer_test_inner_validation_v5",
                      evaluation="validation_diagnostic_only",
                      fold=fold, train_n=len(train_idx), validation_n=len(val_idx),
                      random_state=42 + fold - 1,
                      finalized_at=datetime.now(timezone.utc).isoformat(),
                      model_sha256=sha(out / "model.joblib"),
                      validation_predictions_sha256=sha(out / "validation_predictions.tsv.gz"))
        write_json(out / "validation_metrics.json", scores)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fold", type=int, choices=range(1, 6))
    args = parser.parse_args()
    ctx = context()
    train(ctx, [args.fold] if args.fold else range(1, 6))


if __name__ == "__main__":
    main()
