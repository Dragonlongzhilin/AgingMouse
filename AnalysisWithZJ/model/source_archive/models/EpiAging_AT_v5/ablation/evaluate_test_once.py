"""One masked outer-test inference per frozen cell/mark/fold condition."""
import argparse
import json
import os
from datetime import datetime, timezone

import pandas as pd
import torch

from common import (CELLS, CONFIG, MARKS, MODEL_CONFIG, PROBS,
                    full_fold, load_dataset, mask_fold, metrics_from_predictions,
                    predictions, role, scalers, setup, sha, signature, v4,
                    verify_full_cell, write_json, write_tsv)
from evaluate_masking import validate_saved


def now():
    return datetime.now(timezone.utc).isoformat()


def completed(cell, mark, fold):
    out = mask_fold(cell, mark, fold)
    receipt_path = out / "test_evaluation_receipt.json"
    if not receipt_path.exists():
        return False
    sig = signature(cell, mark, fold)
    assert json.loads((out / "signature.json").read_text()) == sig
    receipt = json.loads(receipt_path.read_text())
    started = json.loads((out / "test_evaluation_started.json").read_text())
    assert receipt["started_at"] == started["started_at"]
    assert receipt["checkpoint_sha256"] == sig["full_checkpoint_sha256"]
    assert receipt["predictions_sha256"] == sha(out / "test_predictions.tsv.gz")
    assert receipt["metrics_sha256"] == sha(out / "test_metrics.json")
    assert receipt["signature_sha256"] == sha(out / "signature.json")
    metrics = json.loads((out / "test_metrics.json").read_text())
    assert metrics["checkpoint_sha256"] == sig["full_checkpoint_sha256"]
    frame = pd.read_csv(out / "test_predictions.tsv.gz", sep="\t")
    expected = role(cell, fold, "test")
    assert frame.gene_id.tolist() == expected.gene_id.tolist()
    assert frame.true_label.tolist() == expected.label.tolist()
    actual = metrics_from_predictions(frame)
    for key in ("acc", "macro_f1", "balanced_acc"):
        assert abs(actual[key] - metrics[key]) < 1e-12
    assert actual["confusion_matrix"] == metrics["confusion_matrix"]
    return True


def gate(cell):
    verify_full_cell(cell, check_dataset=False)
    for fold in range(1, 6):
        for mark in MARKS:
            validate_saved(cell, mark, fold)
            out = mask_fold(cell, mark, fold)
            if completed(cell, mark, fold):
                continue
            assert not (out / "test_evaluation_started.json").exists(), (
                "Uncertain test attempt requires review", out)
            assert not (out / "test_predictions.tsv.gz").exists()
            assert not (out / "test_metrics.json").exists()


def run(cell):
    assert cell in CELLS
    setup()
    gate(cell)
    obj = load_dataset(cell)
    cfg = json.loads(MODEL_CONFIG.read_text())
    for fold in range(1, 6):
        pending = [mark for mark in MARKS if not completed(cell, mark, fold)]
        if not pending:
            continue
        test_group = role(cell, fold, "test")
        indices = test_group.dataset_index.astype(int).tolist()
        assert [obj["gene_ids"][index] for index in indices] == test_group.gene_id.tolist()
        assert obj["labels"][indices].tolist() == test_group.label.tolist()
        full = full_fold(cell, fold)
        full_val = json.loads((full / "validation_metrics.json").read_text())
        model = v4().make_model(list(MARKS), 42 + fold - 1)
        model.load_state_dict(torch.load(full / "best_model.pt",
                                         map_location="cpu", weights_only=True))
        weights = torch.tensor(full_val["class_weights"], dtype=torch.float32)
        criterion = torch.nn.CrossEntropyLoss(weight=weights)
        loader = v4().loader(obj, indices, list(MARKS), scalers(cell, fold),
                             workers=cfg["num_workers"],
                             batch_size=cfg["batch_size"])
        for mark in pending:
            out = mask_fold(cell, mark, fold)
            sig = signature(cell, mark, fold)
            started_at = now()
            with (out / "test_evaluation_started.json").open("x") as stream:
                json.dump(dict(method="masking/" + mark, celltype=cell,
                               fold=fold, started_at=started_at,
                               checkpoint_sha256=sig["full_checkpoint_sha256"],
                               signature_sha256=sha(out / "signature.json")),
                          stream, indent=2, sort_keys=True)
                stream.write("\n")
                stream.flush()
                os.fsync(stream.fileno())
            result = v4().evaluate(model, loader, criterion, mask=mark)
            frame = predictions(cell, fold, "test",
                                result["genes"], result["probs"])
            assert frame.gene_id.tolist() == test_group.gene_id.tolist()
            write_tsv(out / "test_predictions.tsv.gz", frame)
            metrics = result["metrics"]
            metrics.update(protocol=CONFIG["protocol"], method="masking/" + mark,
                           evaluation="masked_test_once_after_rule_freeze",
                           fold=fold, checkpoint_sha256=sig["full_checkpoint_sha256"],
                           evaluated_at=now())
            write_json(out / "test_metrics.json", metrics)
            write_json(out / "test_evaluation_receipt.json",
                       dict(method="masking/" + mark, celltype=cell, fold=fold,
                            started_at=started_at, completed_at=now(),
                            checkpoint_sha256=sig["full_checkpoint_sha256"],
                            signature_sha256=sha(out / "signature.json"),
                            full_test_receipt_sha256=sig["full_test_receipt_sha256"],
                            predictions_sha256=sha(out / "test_predictions.tsv.gz"),
                            metrics_sha256=sha(out / "test_metrics.json"),
                            evaluation="masked_test_once_after_rule_freeze"))
            completed(cell, mark, fold)
            print(json.dumps(dict(celltype=cell, fold=fold, mark=mark,
                                  phase="test", macro_f1=metrics["macro_f1"])),
                  flush=True)
    return dict(status="passed", celltype=cell, test_conditions=30)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell", required=True, choices=CELLS)
    args = parser.parse_args()
    print(json.dumps(run(args.cell), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
