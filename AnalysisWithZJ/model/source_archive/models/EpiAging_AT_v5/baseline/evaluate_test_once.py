"""Evaluate each frozen five-fold baseline on outer test exactly once."""
import argparse
import json
from datetime import datetime, timezone

import joblib
import torch

from common import (METHODS, context, indices, load_dataset, method_marks,
                    predictions, require_signature, scalers, setup, sha,
                    v4_common, write_json, write_tsv)
from rf_features import features
from validate_splits import validate_cell


def now():
    return datetime.now(timezone.utc).isoformat()


def completed(ctx, method, fold):
    out = ctx.fold_root(method, fold)
    receipt_path = out / "test_evaluation_receipt.json"
    if not receipt_path.exists():
        return False
    receipt = json.loads(receipt_path.read_text())
    assert receipt["predictions_sha256"] == sha(out / "test_predictions.tsv.gz")
    assert receipt["metrics_sha256"] == sha(out / "test_metrics.json")
    assert receipt["model_sha256"] == sha(
        out / ("model.joblib" if method == "rf_full" else "best_model.pt"))
    require_signature(ctx, method, fold)
    return True


def evaluate(ctx, method):
    assert method in METHODS
    setup(ctx)
    validate_cell(ctx, check_dataset=False)
    v4 = v4_common(str(ctx.v4_code))
    for fold in range(1, 6):
        out = ctx.fold_root(method, fold)
        require_signature(ctx, method, fold)
        val = json.loads((out / "validation_metrics.json").read_text())
        model_path = out / ("model.joblib" if method == "rf_full" else "best_model.pt")
        model_hash = sha(model_path)
        assert model_hash == val["model_sha256" if method == "rf_full"
                                 else "checkpoint_sha256"]
        assert val["validation_predictions_sha256"] == sha(
            out / "validation_predictions.tsv.gz")
    status = [completed(ctx, method, fold) for fold in range(1, 6)]
    if all(status):
        return dict(celltype=ctx.cell, method=method, state="already_completed")
    assert not any(status), "Mixed completed test receipts require manual review"
    for fold in range(1, 6):
        out = ctx.fold_root(method, fold)
        assert not (out / "test_evaluation_started.json").exists(), (
            "Test was already started; manual review required", out)
        assert not (out / "test_predictions.tsv.gz").exists()
        assert not (out / "test_metrics.json").exists()
    obj = load_dataset(str(ctx.dataset), str(ctx.v4_code), str(ctx.schema))
    matrix = features(obj, ctx.v4_code)[0] if method == "rf_full" else None
    for fold in range(1, 6):
        out = ctx.fold_root(method, fold)
        val = json.loads((out / "validation_metrics.json").read_text())
        model_path = out / ("model.joblib" if method == "rf_full" else "best_model.pt")
        model_hash = sha(model_path)
        started = now()
        assert started > val["finalized_at"]
        marker = out / "test_evaluation_started.json"
        with marker.open("x") as stream:
            json.dump(dict(fold=fold, method=method, started_at=started,
                           model_sha256=model_hash), stream, indent=2)
            stream.write("\n")
            stream.flush()
        test_idx = indices(ctx, fold, "test")
        if method == "rf_full":
            model = joblib.load(model_path)
            assert model.classes_.tolist() == [0, 1, 2]
            probabilities = model.predict_proba(matrix[test_idx])
            genes = ctx.role(fold, "test").gene_id.tolist()
            scores = v4.core.evaluate_predictions(
                obj["labels"][test_idx].numpy(), probabilities.argmax(axis=1),
                probabilities)
        else:
            marks = method_marks(method)
            model = v4.make_model(marks, 42 + fold - 1)
            model.load_state_dict(torch.load(model_path, map_location="cpu",
                                             weights_only=True))
            weights = torch.tensor(val["class_weights"], dtype=torch.float32)
            criterion = torch.nn.CrossEntropyLoss(weight=weights)
            cfg = json.loads(ctx.model_config.read_text())
            loader = v4.loader(obj, test_idx, marks, scalers(ctx, fold, marks),
                               workers=cfg["num_workers"],
                               batch_size=cfg["batch_size"])
            result = v4.evaluate(model, loader, criterion)
            probabilities, genes, scores = (result["probs"], result["genes"],
                                             result["metrics"])
        frame = predictions(ctx, fold, genes, probabilities, "test")
        write_tsv(out / "test_predictions.tsv.gz", frame)
        scores.update(protocol="nested_outer_test_inner_validation_v5",
                      evaluation="test_independent_of_model_selection",
                      method=method, fold=fold, model_sha256=model_hash,
                      evaluated_at=now())
        write_json(out / "test_metrics.json", scores)
        write_json(out / "test_evaluation_receipt.json",
                   dict(method=method, fold=fold, started_at=started,
                        completed_at=now(), model_sha256=model_hash,
                        predictions_sha256=sha(out / "test_predictions.tsv.gz"),
                        metrics_sha256=sha(out / "test_metrics.json"),
                        evaluation="test_independent_of_model_selection"))
    return dict(celltype=ctx.cell, method=method, state="completed", folds=5)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=METHODS, required=True)
    args = parser.parse_args()
    result = evaluate(context(), args.method)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
