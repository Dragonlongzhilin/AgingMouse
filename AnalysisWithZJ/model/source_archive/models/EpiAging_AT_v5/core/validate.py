"""Final read-only scientific and artifact validation."""
import json
import numpy as np
import pandas as pd
from PIL import Image
from common import *
from prepare_splits import validate_splits

def main():
    setup()
    check_execution()
    split_result = validate_splits()
    parts = []
    for fold in range(1, 6):
        out = fold_path(fold)
        assert json.loads((out / "signature.json").read_text()) == signature(fold)
        val = json.loads((out / "validation_metrics.json").read_text())
        test = json.loads((out / "test_metrics.json").read_text())
        receipt = json.loads((out / "test_evaluation_receipt.json").read_text())
        started = json.loads((out / "test_evaluation_started.json").read_text())
        assert val["evaluation"] == "validation_checkpoint_selection"
        assert test["evaluation"] == "test_independent_of_checkpoint_selection"
        assert started["started_at"] > val["finalized_at"]
        assert receipt["started_at"] == started["started_at"]
        assert test["checkpoint_sha256"] == sha(out / "best_model.pt")
        assert receipt["predictions_sha256"] == sha(out / "test_predictions.tsv.gz")
        assert receipt["metrics_sha256"] == sha(out / "test_metrics.json")
        hist = pd.read_csv(out / "history.tsv", sep="\t")
        assert int(hist.loc[hist.val_macro_f1.idxmax(), "epoch"]) == val["best_epoch"]
        assert len(hist) == val["stop_epoch"] and len(hist) <= 40
        roles = {role: read_role(fold, role) for role in ("train", "validation", "test")}
        assert val["train_n"] == len(roles["train"]) and val["validation_n"] == len(roles["validation"])
        weights = core.compute_class_weights(np.asarray(roles["train"].label, dtype=int)).tolist()
        assert np.allclose(weights, val["class_weights"], atol=1e-7)
        cfg = json.loads((split_path(fold) / "split_config.json").read_text())
        assert cfg["scaler_fit_gene_ids_sha256"] == sha(split_path(fold) / "train_gene_ids.tsv")
        pred = pd.read_csv(out / "test_predictions.tsv.gz", sep="\t")
        assert pred.gene_id.tolist() == roles["test"].gene_id.tolist()
        scores = core.evaluate_predictions(pred.true_label.to_numpy(), pred.pred_label.to_numpy(),
                                           pred[["prob_unchanged", "prob_up", "prob_down"]].to_numpy())
        for key in ("acc", "macro_f1", "balanced_acc"):
            assert abs(scores[key] - test[key]) < 1e-12
        assert scores["confusion_matrix"] == test["confusion_matrix"]
        parts.append(pred)
    oof = pd.concat(parts, ignore_index=True)
    saved = pd.read_csv(ROOT / "summary/test_oof_predictions.tsv.gz", sep="\t")
    pd.testing.assert_frame_equal(oof, saved, check_dtype=False)
    assert len(oof) == len(read_cohort()) and oof.gene_id.is_unique
    paired = pd.read_csv(ROOT / "summary/v4_v5_paired_predictions.tsv.gz", sep="\t")
    assert len(paired) == len(read_cohort()) and paired.gene_id.is_unique
    assert set(paired.gene_id) == set(oof.gene_id)
    for name in ("v5_full_training_curves.png", "v5_full_test_v4_comparison.png"):
        path = ROOT / "summary/figures" / name
        with Image.open(path) as picture:
            picture.verify()
        assert path.stat().st_size > 10000
    result = dict(status="passed", protocol=PROTOCOL, celltype=CELL, folds=5, genes=len(read_cohort()),
                  split_validation=split_result, figures=2)
    write_json(ROOT / "summary/validation.json", result, frozen=True)
    print(json.dumps(result), flush=True)

if __name__ == "__main__":
    main()
