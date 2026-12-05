"""Freeze all 30 validation masking conditions for one V5 cell."""
import argparse
import json
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import torch

from common import (CELLS, CONFIG, MARKS, MODEL_CONFIG, cell_root,
                    full_fold, load_dataset, mask_fold, predictions,
                    role, scalers, setup, sha, signature, v4,
                    verify_full_cell, write_json, write_tsv)


def now():
    return datetime.now(timezone.utc).isoformat()


def validate_saved(cell, mark, fold):
    out = mask_fold(cell, mark, fold)
    sig = signature(cell, mark, fold)
    assert json.loads((out / "signature.json").read_text()) == sig
    saved = json.loads((out / "validation_metrics.json").read_text())
    assert saved["checkpoint_sha256"] == sig["full_checkpoint_sha256"]
    assert saved["validation_predictions_sha256"] == sha(
        out / "validation_predictions.tsv.gz")
    pred = pd.read_csv(out / "validation_predictions.tsv.gz", sep="\t")
    expected = role(cell, fold, "validation")
    assert pred.gene_id.tolist() == expected.gene_id.tolist()
    assert pred.true_label.tolist() == expected.label.tolist()
    return saved


def run(cell):
    assert cell in CELLS
    setup()
    verify_full_cell(cell, check_dataset=False)
    obj = load_dataset(cell)
    for fold in range(1, 6):
        val_group = role(cell, fold, "validation")
        indices = val_group.dataset_index.astype(int).tolist()
        assert [obj["gene_ids"][index] for index in indices] == val_group.gene_id.tolist()
        assert obj["labels"][indices].tolist() == val_group.label.tolist()
        full = full_fold(cell, fold)
        full_val = json.loads((full / "validation_metrics.json").read_text())
        model = v4().make_model(list(MARKS), 42 + fold - 1)
        model.load_state_dict(torch.load(full / "best_model.pt",
                                         map_location="cpu", weights_only=True))
        weights = torch.tensor(full_val["class_weights"], dtype=torch.float32)
        criterion = torch.nn.CrossEntropyLoss(weight=weights)
        cfg = json.loads(MODEL_CONFIG.read_text())
        loader = v4().loader(obj, indices, list(MARKS), scalers(cell, fold),
                             workers=cfg["num_workers"],
                             batch_size=cfg["batch_size"])
        for mark in MARKS:
            out = mask_fold(cell, mark, fold)
            sig = signature(cell, mark, fold)
            config = dict(method="masking/" + mark, celltype=cell,
                          marks=list(MARKS), mask_rule=CONFIG["mask_rule"],
                          protocol=CONFIG["protocol"],
                          full_source="V5 Full best_model.pt for the matching fold")
            write_json(cell_root(cell) / "masking" / mark / "config.json", config)
            write_json(out / "signature.json", sig)
            write_json(out / "full_checkpoint_reference.json",
                       dict(path=str(full / "best_model.pt"),
                            sha256=sig["full_checkpoint_sha256"]))
            if (out / "validation_metrics.json").exists():
                validate_saved(cell, mark, fold)
                continue
            assert not (out / "validation_predictions.tsv.gz").exists()
            result = v4().evaluate(model, loader, criterion, mask=mark)
            frame = predictions(cell, fold, "validation",
                                result["genes"], result["probs"])
            assert frame.gene_id.tolist() == val_group.gene_id.tolist()
            write_tsv(out / "validation_predictions.tsv.gz", frame)
            scores = result["metrics"]
            scores.update(protocol=CONFIG["protocol"], method="masking/" + mark,
                          evaluation="validation_diagnostic_only", fold=fold,
                          checkpoint_sha256=sig["full_checkpoint_sha256"],
                          signature_sha256=sha(out / "signature.json"),
                          validation_predictions_sha256=sha(
                              out / "validation_predictions.tsv.gz"),
                          finalized_at=now())
            write_json(out / "validation_metrics.json", scores)
            print(json.dumps(dict(celltype=cell, fold=fold, mark=mark,
                                  phase="validation",
                                  macro_f1=scores["macro_f1"])), flush=True)
    for fold in range(1, 6):
        for mark in MARKS:
            validate_saved(cell, mark, fold)
    return dict(status="passed", celltype=cell,
                validation_conditions=30, test_conditions=0)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell", required=True, choices=CELLS)
    args = parser.parse_args()
    print(json.dumps(run(args.cell), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
