"""One independent test evaluation per frozen V5 Full fold."""
import json
import pickle
from datetime import datetime, timezone
from common import *
from prepare_splits import validate_splits

def utc_now():
    return datetime.now(timezone.utc).isoformat()

def main():
    setup()
    check_execution()
    validate_splits()
    # Gate all five checkpoint selections before the first test evaluation.
    for fold in range(1, 6):
        out = fold_path(fold)
        assert json.loads((out / "signature.json").read_text()) == signature(fold)
        val = json.loads((out / "validation_metrics.json").read_text())
        assert val["evaluation"] == "validation_checkpoint_selection"
        assert sha(out / "best_model.pt") == val["checkpoint_sha256"]
        assert not (out / "test_evaluation_started.json").exists(), f"Test already started: fold {fold}"
        assert not (out / "test_metrics.json").exists(), f"Test already completed: fold {fold}"
    obj = v4.load_dataset(CELL)
    for fold in range(1, 6):
        out = fold_path(fold)
        val = json.loads((out / "validation_metrics.json").read_text())
        started = utc_now()
        assert started > val["finalized_at"]
        write_json(out / "test_evaluation_started.json",
                   dict(fold=fold, started_at=started, checkpoint_sha256=val["checkpoint_sha256"]),
                   frozen=True)
        indices = read_role(fold, "test").dataset_index.astype(int).tolist()
        with (split_path(fold) / "scaler.pkl").open("rb") as stream:
            scalers = pickle.load(stream)
        model = v4.make_model(v4.MARKS, MODEL["seed"] + fold - 1)
        model.load_state_dict(torch.load(out / "best_model.pt", map_location="cpu", weights_only=True))
        weights = torch.tensor(val["class_weights"], dtype=torch.float32)
        criterion = torch.nn.CrossEntropyLoss(weight=weights)
        test_loader = v4.loader(obj, indices, v4.MARKS, scalers)
        result = v4.evaluate(model, test_loader, criterion)
        assert result["genes"] == read_role(fold, "test").gene_id.tolist()
        v4.predictions(result, obj, indices, fold, out / "test_predictions.tsv.gz")
        metrics = result["metrics"]
        metrics.update(protocol=PROTOCOL,
                       evaluation="test_independent_of_checkpoint_selection",
                       fold=fold, checkpoint_sha256=val["checkpoint_sha256"],
                       best_epoch=val["best_epoch"], parameter_count=1795587,
                       evaluated_at=utc_now())
        write_json(out / "test_metrics.json", metrics, frozen=True)
        write_json(out / "test_evaluation_receipt.json",
                   dict(fold=fold, started_at=started, completed_at=utc_now(),
                        checkpoint_sha256=val["checkpoint_sha256"],
                        predictions_sha256=sha(out / "test_predictions.tsv.gz"),
                        metrics_sha256=sha(out / "test_metrics.json"),
                        evaluation="test_independent_of_checkpoint_selection"), frozen=True)
        print(json.dumps(dict(fold=fold, n=metrics["n_samples"], acc=metrics["acc"],
                              macro_f1=metrics["macro_f1"], balanced_acc=metrics["balanced_acc"])),
              flush=True)

if __name__ == "__main__":
    main()
