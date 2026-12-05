"""V5 Full training protocol with exactly one selected histone modality."""
import argparse
import gc
import json
import random
import time
from datetime import datetime, timezone

import numpy as np
import pandas as pd
import torch

from common import (MARKS, context, indices, load_dataset, predictions,
                    require_signature, scalers, setup, sha, signature, v4_common,
                    write_json, write_tsv)
from validate_splits import validate_cell


def train_fold(ctx, obj, mark, fold, model_config):
    method = f"single/{mark}"
    v4 = v4_common(str(ctx.v4_code))
    out = ctx.fold_root(method, fold)
    sig = signature(ctx, method, fold)
    write_json(out / "signature.json", sig)
    if (out / "validation_metrics.json").exists():
        require_signature(ctx, method, fold)
        saved = json.loads((out / "validation_metrics.json").read_text())
        assert saved["checkpoint_sha256"] == sha(out / "best_model.pt")
        assert saved["validation_predictions_sha256"] == sha(out / "validation_predictions.tsv.gz")
        return
    tr = indices(ctx, fold, "train")
    va = indices(ctx, fold, "validation")
    mark_scaler = scalers(ctx, fold, [mark])
    seed = model_config["seed"] + fold - 1
    model = v4.make_model([mark], seed)
    parameter_count = sum(p.numel() for p in model.parameters())
    assert 0 < parameter_count < 1795587
    weights = v4.core.compute_class_weights(obj["labels"][tr].numpy())
    criterion = torch.nn.CrossEntropyLoss(weight=weights)
    optimizer = torch.optim.AdamW(model.parameters(), lr=model_config["lr"],
                                   weight_decay=model_config["weight_decay"])
    generator = torch.Generator().manual_seed(seed)
    train_loader = v4.loader(obj, tr, [mark], mark_scaler, True, generator,
                             workers=model_config["num_workers"],
                             batch_size=model_config["batch_size"])
    val_loader = v4.loader(obj, va, [mark], mark_scaler,
                           workers=model_config["num_workers"],
                           batch_size=model_config["batch_size"])
    history, best, best_epoch, patience, start = [], -1.0, 0, 0, 1
    last = out / "last_checkpoint.pt"
    if last.exists():
        saved = torch.load(last, map_location="cpu", weights_only=False)
        assert saved["signature"] == sig
        model.load_state_dict(saved["model"])
        optimizer.load_state_dict(saved["optimizer"])
        history, best, best_epoch, patience = (saved["history"], saved["best"],
                                               saved["best_epoch"], saved["patience"])
        start = saved["epoch"] + 1
        random.setstate(saved["random"])
        np.random.set_state(saved["numpy"])
        torch.set_rng_state(saved["torch"])
        generator.set_state(saved["loader"])
    for epoch in range(start, model_config["epochs"] + 1):
        if patience >= model_config["patience"]:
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
        row = dict(epoch=epoch, train_loss=loss_sum / weight_sum,
                   val_loss=val["loss"], val_acc=val["acc"],
                   val_macro_f1=val["macro_f1"],
                   val_balanced_acc=val["balanced_acc"],
                   seconds=time.monotonic() - started)
        history.append(row)
        if val["macro_f1"] > best:
            best, best_epoch, patience = val["macro_f1"], epoch, 0
            v4.core.save_checkpoint(model.state_dict(), out / "best_model.pt")
        else:
            patience += 1
        write_tsv(out / "history.tsv", pd.DataFrame(history), frozen=False)
        v4.core.save_checkpoint(dict(
            signature=sig, model=model.state_dict(), optimizer=optimizer.state_dict(),
            history=history, best=best, best_epoch=best_epoch, patience=patience,
            epoch=epoch, random=random.getstate(), numpy=np.random.get_state(),
            torch=torch.get_rng_state(), loader=generator.get_state()), last)
    assert history and best_epoch == int(pd.DataFrame(history).loc[
        pd.DataFrame(history).val_macro_f1.idxmax(), "epoch"])
    model.load_state_dict(torch.load(out / "best_model.pt",
                                     map_location="cpu", weights_only=True))
    result = v4.evaluate(model, val_loader, criterion)
    assert abs(result["metrics"]["macro_f1"] - best) < 1e-12
    val_frame = predictions(ctx, fold, result["genes"], result["probs"], "validation")
    write_tsv(out / "validation_predictions.tsv.gz", val_frame)
    metrics = result["metrics"]
    metrics.update(protocol="nested_outer_test_inner_validation_v5",
                   evaluation="validation_checkpoint_selection", fold=fold,
                   method=method, best_epoch=best_epoch, stop_epoch=len(history),
                   stop_reason="patience" if patience >= model_config["patience"]
                   else "max_epochs", class_weights=weights.tolist(),
                   parameter_count=parameter_count, train_n=len(tr), validation_n=len(va),
                   checkpoint_sha256=sha(out / "best_model.pt"),
                   finalized_at=datetime.now(timezone.utc).isoformat(),
                   validation_predictions_sha256=sha(out / "validation_predictions.tsv.gz"))
    write_json(out / "validation_metrics.json", metrics)
    del train_loader, val_loader, model, optimizer
    gc.collect()


def train(ctx, mark, folds=range(1, 6)):
    assert mark in MARKS
    setup(ctx)
    validate_cell(ctx, check_dataset=False)
    cfg = json.loads(ctx.model_config.read_text())
    method = f"single/{mark}"
    write_json(ctx.method_root(method) / "config.json",
               dict(protocol="nested_outer_test_inner_validation_v5",
                    method=method, marks=[mark], model=cfg,
                    initialization="extract shared modules from same untrained Full seed"))
    obj = load_dataset(str(ctx.dataset), str(ctx.v4_code), str(ctx.schema))
    for fold in folds:
        train_fold(ctx, obj, mark, fold, cfg)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mark", choices=MARKS, required=True)
    parser.add_argument("--fold", type=int, choices=range(1, 6))
    args = parser.parse_args()
    ctx = context()
    train(ctx, args.mark, [args.fold] if args.fold else range(1, 6))


if __name__ == "__main__":
    main()
