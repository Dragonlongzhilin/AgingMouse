"""Train five Full folds using inner validation only; no test loader or metrics."""
import argparse
import gc
import json
import pickle
import random
import time
from datetime import datetime, timezone
from common import *
from prepare_splits import validate_splits

def run_fold(fold, obj):
    split = split_path(fold)
    out = fold_path(fold)
    out.mkdir(parents=True, exist_ok=True)
    sig = signature(fold)
    write_json(out / "signature.json", sig, frozen=True)
    if (out / "validation_metrics.json").exists():
        print(json.dumps(dict(fold=fold, state="completed")), flush=True)
        return
    tr = read_role(fold, "train").dataset_index.astype(int).tolist()
    va = read_role(fold, "validation").dataset_index.astype(int).tolist()
    with (split / "scaler.pkl").open("rb") as stream:
        scalers = pickle.load(stream)
    seed = MODEL["seed"] + fold - 1
    model = v4.make_model(v4.MARKS, seed)
    assert sum(p.numel() for p in model.parameters()) == 1795587
    weights = core.compute_class_weights(obj["labels"][tr].numpy())
    criterion = torch.nn.CrossEntropyLoss(weight=weights)
    optimizer = torch.optim.AdamW(model.parameters(), lr=MODEL["lr"], weight_decay=MODEL["weight_decay"])
    generator = torch.Generator().manual_seed(seed)
    train_loader = v4.loader(obj, tr, v4.MARKS, scalers, True, generator)
    val_loader = v4.loader(obj, va, v4.MARKS, scalers)
    history, best, best_epoch, patience, start = [], -1.0, 0, 0, 1
    last = out / "last_checkpoint.pt"
    if last.exists():
        saved = torch.load(last, map_location="cpu", weights_only=False)
        assert saved["signature"] == sig
        model.load_state_dict(saved["model"])
        optimizer.load_state_dict(saved["optimizer"])
        history, best, best_epoch, patience = (
            saved["history"], saved["best"], saved["best_epoch"], saved["patience"])
        start = saved["epoch"] + 1
        random.setstate(saved["random"])
        np.random.set_state(saved["numpy"])
        torch.set_rng_state(saved["torch"])
        generator.set_state(saved["loader"])
    for epoch in range(start, MODEL["epochs"] + 1):
        if patience >= MODEL["patience"]:
            break
        started = time.monotonic()
        model.train()
        loss_sum = weight_sum = 0.0
        for batch in train_loader:
            optimizer.zero_grad(set_to_none=True)
            output = model(batch["modalities"])
            loss = criterion(output["logits"], batch["label"])
            assert torch.isfinite(loss)
            loss.backward()
            optimizer.step()
            weight = float(weights[batch["label"]].sum())
            loss_sum += float(loss.detach()) * weight
            weight_sum += weight
        val = v4.evaluate(model, val_loader, criterion)["metrics"]
        row = dict(epoch=epoch, train_loss=loss_sum / weight_sum, val_loss=val["loss"],
                   val_acc=val["acc"], val_macro_f1=val["macro_f1"],
                   val_balanced_acc=val["balanced_acc"], seconds=time.monotonic() - started)
        history.append(row)
        if val["macro_f1"] > best:
            best, best_epoch, patience = val["macro_f1"], epoch, 0
            core.save_checkpoint(model.state_dict(), out / "best_model.pt")
        else:
            patience += 1
        write_tsv(out / "history.tsv", pd.DataFrame(history))
        core.save_checkpoint(dict(signature=sig, model=model.state_dict(),
                                  optimizer=optimizer.state_dict(), history=history,
                                  best=best, best_epoch=best_epoch, patience=patience, epoch=epoch,
                                  random=random.getstate(), numpy=np.random.get_state(),
                                  torch=torch.get_rng_state(), loader=generator.get_state()), last)
        print(json.dumps(dict(fold=fold, **row, best_epoch=best_epoch)), flush=True)
    assert history and best_epoch == int(pd.DataFrame(history).loc[
        pd.DataFrame(history).val_macro_f1.idxmax(), "epoch"])
    model.load_state_dict(torch.load(out / "best_model.pt", map_location="cpu", weights_only=True))
    val = v4.evaluate(model, val_loader, criterion)["metrics"]
    assert abs(val["macro_f1"] - best) < 1e-12
    val.update(protocol=PROTOCOL, evaluation="validation_checkpoint_selection",
               fold=fold, best_epoch=best_epoch, stop_epoch=len(history),
               stop_reason="patience" if patience >= MODEL["patience"] else "max_epochs",
               class_weights=weights.tolist(), parameter_count=1795587,
               train_n=len(tr), validation_n=len(va),
               checkpoint_sha256=sha(out / "best_model.pt"),
               finalized_at=datetime.now(timezone.utc).isoformat())
    write_json(out / "validation_metrics.json", val, frozen=True)
    del train_loader, val_loader, model, optimizer
    gc.collect()

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--fold", type=int, choices=range(1, 6))
    args = parser.parse_args()
    setup()
    check_execution()
    validate_splits()
    obj = v4.load_dataset(CELL)
    for fold in ([args.fold] if args.fold else range(1, 6)):
        run_fold(fold, obj)

if __name__ == "__main__":
    main()
