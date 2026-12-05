import os
import sys
import json
import time
import pickle
import random
import hashlib
import argparse
from pathlib import Path
from copy import deepcopy
from functools import partial

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
import yaml

from sklearn.metrics import (
    accuracy_score,
    f1_score,
    balanced_accuracy_score,
    confusion_matrix,
    classification_report,
    roc_auc_score,
    average_precision_score
)
from torch.utils.data import Dataset, DataLoader
from tqdm import tqdm


# =========================
# Config
# =========================
OUT_DIR = Path("/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model/output/EpiAging_AT_v3_dual5fold")
CONFIG_FILE = OUT_DIR / "02_pilot/liver_Hepatocytes/split_comparison/shared_model_config.yaml"

BATCH_SIZE = 64
EPOCHS = 40
LR = 1e-4
WEIGHT_DECAY = 1e-4
NUM_WORKERS = 2
NUM_THREADS = 8
DEVICE = "cpu"
SEED = 42
N_FOLDS = 5
NUM_CLASSES = 3
PATIENCE = 6
BEST_METRIC = "macro_f1"

D_MODEL = 128
NHEAD = 4
NUM_LAYERS = 2
FF_DIM = 256
DROPOUT = 0.1
MLP_HIDDEN = 128
LABEL_NAMES = ["unchanged", "up", "down"]
SCHEME_NAMES = {"A": "scheme_A_optimized_outer5fold", "B": "scheme_B_legacy_original5fold"}


# =========================
# User options
# =========================
def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", type=str, default="single_celltype", choices=["single_celltype"])
    parser.add_argument("--target_tissue", type=str, default="liver")
    parser.add_argument("--target_celltype", type=str, default="Hepatocytes")
    parser.add_argument("--scheme", type=str, required=True, choices=["A", "B"])
    parser.add_argument("--best_metric", type=str, default="macro_f1", choices=["macro_f1", "val_loss"])
    parser.add_argument("--num_threads", type=int, default=8)
    parser.add_argument("--num_workers", type=int, default=2)
    parser.add_argument("--folds", type=int, nargs="+", default=[1, 2, 3, 4, 5])
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--smoke_test", action="store_true")
    return parser.parse_args()


# =========================
# Utils
# =========================
def set_seed(seed):
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)


def file_sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def save_json(data, path):
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False))
    tmp.replace(path)


def save_checkpoint(data, path):
    tmp = path.with_name(path.name + ".tmp")
    torch.save(data, tmp)
    tmp.replace(path)


def compute_class_weights(y, num_classes=3):
    counts = np.array([(y == c).sum() for c in range(num_classes)], dtype=np.float32)
    counts[counts == 0] = 1.0
    weights = counts.sum() / (num_classes * counts)
    weights = weights / weights.mean()
    return torch.tensor(weights, dtype=torch.float32)


def evaluate_predictions(y_true, y_pred, y_prob=None):
    report = classification_report(
        y_true, y_pred, labels=[0, 1, 2], target_names=LABEL_NAMES,
        output_dict=True, zero_division=0
    )
    metrics = {
        "n_samples": len(y_true),
        "acc": float(accuracy_score(y_true, y_pred)),
        "macro_f1": float(f1_score(y_true, y_pred, labels=[0, 1, 2], average="macro", zero_division=0)),
        "balanced_acc": float(balanced_accuracy_score(y_true, y_pred)),
        "confusion_matrix": confusion_matrix(y_true, y_pred, labels=[0, 1, 2]).tolist()
    }
    for i, name in enumerate(LABEL_NAMES):
        for metric in ["precision", "recall", "f1-score", "support"]:
            metrics[name + "_" + metric.replace("-score", "")] = float(report[name][metric])
        if y_prob is not None:
            binary = (y_true == i).astype(int)
            metrics[name + "_auroc"] = float(roc_auc_score(binary, y_prob[:, i])) if len(np.unique(binary)) == 2 else None
            metrics[name + "_auprc"] = float(average_precision_score(binary, y_prob[:, i])) if binary.sum() else None
    return metrics


# =========================
# Dataset
# =========================
class EATSequenceDataset(Dataset):
    def __init__(self, obj, indices, marks, scalers=None):
        self.obj = obj
        self.indices = [int(i) for i in indices]
        self.marks = marks
        self.scalers = scalers

    def __len__(self):
        return len(self.indices)

    def __getitem__(self, idx):
        i = self.indices[idx]
        modalities = {}
        for mark in self.marks:
            m = self.obj["modalities"][mark]
            a, b = map(int, m["offsets"][i:i + 2])
            valid = m["valid_mask"][a:b]
            x = m["tokens"][a:b].clone()
            if self.scalers is not None:
                mean = torch.from_numpy(self.scalers[mark]["mean"])
                std = torch.from_numpy(self.scalers[mark]["std"])
                x[valid] = (x[valid] - mean) / std
            x[~valid] = 0
            modalities[mark] = {
                "x": x,
                "valid_mask": valid,
                "modality_present": bool(m["modality_present"][i])
            }
        return {
            "modalities": modalities,
            "label": int(self.obj["labels"][i]),
            "tissue": self.obj["tissue"],
            "celltype": self.obj["celltype"],
            "gene": self.obj["gene_ids"][i]
        }


def collate_fn(batch, marks):
    out_modalities = {}
    for mark in marks:
        seqs = [b["modalities"][mark] for b in batch]
        max_len = max(len(s["x"]) for s in seqs)
        padded = torch.zeros(len(batch), max_len, 5, dtype=torch.float32)
        padding_mask = torch.ones(len(batch), max_len, dtype=torch.bool)
        present = torch.tensor([s["modality_present"] for s in seqs], dtype=torch.bool)
        for i, s in enumerate(seqs):
            n = len(s["x"])
            padded[i, :n] = s["x"]
            padding_mask[i, :n] = ~s["valid_mask"]
        out_modalities[mark] = {"x": padded, "padding_mask": padding_mask, "modality_present": present}
    return {
        "modalities": out_modalities,
        "label": torch.tensor([b["label"] for b in batch], dtype=torch.long),
        "tissue": [b["tissue"] for b in batch],
        "celltype": [b["celltype"] for b in batch],
        "gene": [b["gene"] for b in batch]
    }


# =========================
# Train-fold scaler
# =========================
def fit_scalers(obj, train_indices, marks):
    scalers = {}
    for mark in marks:
        m = obj["modalities"][mark]
        arrays = []
        for i in train_indices:
            a, b = map(int, m["offsets"][int(i):int(i) + 2])
            x = m["tokens"][a:b][m["valid_mask"][a:b]].numpy()
            if len(x):
                arrays.append(x)
        if arrays:
            mat = np.concatenate(arrays).astype(np.float64)
            mean = mat.mean(axis=0, keepdims=True)
            std = mat.std(axis=0, keepdims=True)
            count = len(mat)
            std[std < 1e-6] = 1.0
        else:
            mean = np.zeros((1, 5))
            std = np.ones((1, 5))
            count = 0
        scalers[mark] = {"mean": mean.astype(np.float32), "std": std.astype(np.float32), "n_valid_tokens": count}
    return scalers


# =========================
# Model
# =========================
class ModalityTransformer(nn.Module):
    def __init__(self, input_dim, d_model=128, nhead=4, num_layers=2, ff_dim=256, dropout=0.1):
        super().__init__()
        self.input_proj = nn.Linear(input_dim, d_model)
        self.cls_token = nn.Parameter(torch.zeros(1, 1, d_model))
        self.pos_dropout = nn.Dropout(dropout)

        enc_layer = nn.TransformerEncoderLayer(
            d_model=d_model,
            nhead=nhead,
            dim_feedforward=ff_dim,
            dropout=dropout,
            batch_first=True,
            activation="gelu"
        )
        self.encoder = nn.TransformerEncoder(enc_layer, num_layers=num_layers)
        self.norm = nn.LayerNorm(d_model)

    def forward(self, x, padding_mask):
        # x: [B, L, F]
        B = x.size(0)
        h = self.input_proj(x)

        cls = self.cls_token.expand(B, 1, -1)
        h = torch.cat([cls, h], dim=1)

        cls_mask = torch.zeros(B, 1, dtype=torch.bool, device=padding_mask.device)
        key_padding_mask = torch.cat([cls_mask, padding_mask], dim=1)

        h = self.pos_dropout(h)
        h = self.encoder(h, src_key_padding_mask=key_padding_mask)
        h = self.norm(h)

        cls_embed = h[:, 0, :]
        return cls_embed


class ModalityAttentionAggregator(nn.Module):
    def __init__(self, d_model=128):
        super().__init__()
        self.q = nn.Linear(d_model, d_model)
        self.k = nn.Linear(d_model, d_model)
        self.v = nn.Linear(d_model, d_model)
        self.scale = d_model ** 0.5

    def forward(self, modality_embeds, modality_present):
        # modality_embeds: [B, M, D]
        modality_embeds = modality_embeds.masked_fill(~modality_present.unsqueeze(-1), 0.0)
        q = self.q(modality_embeds)     # [B, M, D]
        k = self.k(modality_embeds)     # [B, M, D]
        v = self.v(modality_embeds)     # [B, M, D]

        scores = torch.sum(q * k, dim=-1) / self.scale   # [B, M]
        scores = scores.masked_fill(~modality_present, -torch.inf)
        all_missing = ~modality_present.any(dim=1)
        scores[all_missing] = 0.0
        weights = torch.softmax(scores, dim=-1)
        weights = weights.masked_fill(~modality_present, 0.0)

        gene_embed = torch.sum(weights.unsqueeze(-1) * v, dim=1)  # [B, D]
        return gene_embed, weights


class EATHistoneTransformer(nn.Module):
    def __init__(
        self,
        marks,
        input_dim,
        d_model=128,
        nhead=4,
        num_layers=2,
        ff_dim=256,
        dropout=0.1,
        mlp_hidden=128,
        num_classes=3
    ):
        super().__init__()
        self.marks = marks
        self.modality_nets = nn.ModuleDict({
            mark: ModalityTransformer(
                input_dim=input_dim,
                d_model=d_model,
                nhead=nhead,
                num_layers=num_layers,
                ff_dim=ff_dim,
                dropout=dropout
            )
            for mark in marks
        })

        self.aggregator = ModalityAttentionAggregator(d_model=d_model)

        self.classifier = nn.Sequential(
            nn.Linear(d_model, mlp_hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(mlp_hidden, num_classes)
        )

    def forward(self, batch_modalities):
        modality_embeds = []
        for mark in self.marks:
            x = batch_modalities[mark]["x"]
            padding_mask = batch_modalities[mark]["padding_mask"]
            emb = self.modality_nets[mark](x, padding_mask)
            modality_embeds.append(emb)

        modality_embeds = torch.stack(modality_embeds, dim=1)  # [B, M, D]
        modality_present = torch.stack([
            batch_modalities[mark]["modality_present"] for mark in self.marks
        ], dim=1)
        gene_embed, attn_weights = self.aggregator(modality_embeds, modality_present)
        logits = self.classifier(gene_embed)

        return {
            "logits": logits,
            "gene_embed": gene_embed,
            "modality_embeds": modality_embeds,
            "attn_weights": attn_weights
        }


# =========================
# Train / Eval
# =========================
def make_loader(obj, indices, marks, scalers, shuffle, generator=None):
    ds = EATSequenceDataset(obj, indices, marks, scalers=scalers)
    options = {}
    if NUM_WORKERS:
        options = {"multiprocessing_context": "spawn", "persistent_workers": True}
    return DataLoader(
        ds, batch_size=BATCH_SIZE, shuffle=shuffle, num_workers=NUM_WORKERS,
        pin_memory=False, collate_fn=partial(collate_fn, marks=marks),
        generator=generator, **options
    )


def train_one_epoch(model, loader, optimizer, criterion, device, marks):
    model.train()
    total_loss = 0.0
    total_weight = 0.0
    started = time.monotonic()
    for step, batch in enumerate(tqdm(loader, leave=False, disable=not sys.stdout.isatty()), start=1):
        out = model(batch["modalities"])
        loss = criterion(out["logits"], batch["label"])
        if not torch.isfinite(loss):
            raise RuntimeError("Non-finite training loss")
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        weight = float(criterion.weight[batch["label"]].sum())
        total_loss += float(loss.detach()) * weight
        total_weight += weight
        if step % 10 == 0 or step == len(loader):
            print(f"  train batch {step}/{len(loader)}, elapsed={time.monotonic() - started:.1f}s", flush=True)
    return total_loss / total_weight


@torch.inference_mode()
def evaluate(model, loader, criterion, device, marks):
    model.eval()
    total_loss = 0.0
    total_weight = 0.0
    all_true, all_prob, all_attn, all_meta = [], [], [], []
    for batch in loader:
        out = model(batch["modalities"])
        loss = criterion(out["logits"], batch["label"])
        probs = torch.softmax(out["logits"], dim=-1)
        if not torch.isfinite(probs).all() or not torch.isfinite(loss):
            raise RuntimeError("Non-finite evaluation output")
        present = torch.stack([batch["modalities"][m]["modality_present"] for m in marks], dim=1)
        assert torch.all(out["attn_weights"][~present] == 0)
        assert torch.allclose(out["attn_weights"].sum(1), present.any(1).float(), atol=1e-6)
        weight = float(criterion.weight[batch["label"]].sum())
        total_loss += float(loss) * weight
        total_weight += weight
        all_true.append(batch["label"].numpy())
        all_prob.append(probs.numpy())
        all_attn.append(out["attn_weights"].numpy())
        all_meta.extend(zip(batch["tissue"], batch["celltype"], batch["gene"]))
    y_true = np.concatenate(all_true)
    y_prob = np.concatenate(all_prob)
    y_pred = y_prob.argmax(axis=1)
    metrics = evaluate_predictions(y_true, y_pred, y_prob)
    metrics["loss"] = total_loss / total_weight
    return metrics, y_true, y_pred, y_prob, np.concatenate(all_attn), all_meta


# =========================
# Frozen splits
# =========================
def load_fold_indices(obj, split_dir, scheme, fold):
    lookup = {g: i for i, g in enumerate(obj["gene_ids"])}
    def indices(frame):
        assert frame.gene_id.is_unique
        result = [lookup[g] for g in frame.gene_id]
        assert np.array_equal(obj["labels"][result].numpy(), frame.label.to_numpy())
        return result
    if scheme == "A":
        outer = pd.read_csv(split_dir / "outer_manifest.tsv", sep="\t")
        inner = pd.read_csv(split_dir / "inner_manifest.tsv", sep="\t")
        down = pd.read_csv(split_dir / "downsampling_manifest.tsv", sep="\t")
        train = indices(down[down.fold == fold].sort_values("training_order"))
        before = indices(inner[(inner.fold == fold) & (inner.role == "train")])
        val = indices(inner[(inner.fold == fold) & (inner.role == "validation")])
        test = indices(outer[(outer.fold == fold) & (outer.role == "test")])
        assert not (set(train) & set(val) or set(train) & set(test) or set(val) & set(test))
        assert set(train) <= set(before)
        assert set(before) | set(val) | set(test) == set(range(len(obj["gene_ids"])))
    else:
        frame = pd.read_csv(split_dir / "fold_manifest.tsv", sep="\t")
        train = indices(frame[(frame.fold == fold) & (frame.role == "train")])
        val = indices(frame[(frame.fold == fold) & (frame.role == "heldout_earlystop_and_evaluation")])
        test = val.copy()
        before = train.copy()
        assert not set(train) & set(test)
    for subset in [train, val, test]:
        assert subset and len(np.unique(obj["labels"][subset].numpy())) == 3
    return train, val, test, before


def create_model(marks):
    return EATHistoneTransformer(
        marks=marks, input_dim=5, d_model=D_MODEL, nhead=NHEAD,
        num_layers=NUM_LAYERS, ff_dim=FF_DIM, dropout=DROPOUT,
        mlp_hidden=MLP_HIDDEN, num_classes=NUM_CLASSES
    ).to(DEVICE)


def save_predictions(result, marks, fold, out_file):
    metrics, y_true, y_pred, y_prob, attention, metadata = result
    frame = pd.DataFrame(metadata, columns=["tissue", "celltype", "gene_id"])
    frame["gene"] = frame.gene_id
    frame["true_label"] = y_true
    frame["pred_label"] = y_pred
    frame["true_label_name"] = [LABEL_NAMES[i] for i in y_true]
    frame["pred_label_name"] = [LABEL_NAMES[i] for i in y_pred]
    frame["fold"] = fold
    for i, name in enumerate(LABEL_NAMES):
        frame["prob_" + name] = y_prob[:, i]
    for i, mark in enumerate(marks):
        frame["attn_" + mark] = attention[:, i]
    frame.to_csv(out_file, sep="\t", index=False)
    return frame


# =========================
# One fold
# =========================
def run_fold(obj, split_dir, model_dir, scheme, fold, config, args):
    fold_dir = model_dir / f"fold_{fold:02d}"
    fold_dir.mkdir(parents=True, exist_ok=True)
    marks = obj["marks"]
    train_idx, val_idx, test_idx, before_idx = load_fold_indices(obj, split_dir, scheme, fold)
    fold_seed = SEED + fold - 1
    signature = {
        "scheme": scheme, "fold": fold, "fold_seed": fold_seed,
        "dataset_sha256": config["dataset_sha256"],
        "script_sha256": file_sha256(__file__),
        "splits": {p.name: file_sha256(p) for p in sorted(split_dir.glob("*.tsv"))},
        "settings": config["actual_settings"]
    }
    signature_path = fold_dir / "signature.json"
    if signature_path.exists():
        if not args.resume:
            raise RuntimeError(f"Existing fold: {fold_dir}; use --resume")
        assert json.loads(signature_path.read_text()) == signature, "Inputs or code changed; cannot reuse fold"
        if (fold_dir / "metrics.json").exists():
            print(f"Fold {fold}: already completed, verified signature", flush=True)
            return
    else:
        save_json(signature, signature_path)
    set_seed(fold_seed)
    (fold_dir / "config.yaml").write_text(yaml.safe_dump(config, sort_keys=False))
    counts = []
    for role, subset in [("train_before_downsampling", before_idx), ("train", train_idx), ("validation", val_idx), ("test", test_idx)]:
        pd.DataFrame({"gene_id": [obj["gene_ids"][i] for i in subset], "label": obj["labels"][subset].numpy()}).to_csv(
            fold_dir / (role + "_gene_ids.tsv"), sep="\t", index=False
        )
        counts.append({"role": role, "n_genes": len(subset), **{LABEL_NAMES[c]: int((obj["labels"][subset] == c).sum()) for c in range(3)}})
    pd.DataFrame(counts).to_csv(fold_dir / "class_counts.tsv", sep="\t", index=False)
    print(f"\n===== Scheme {scheme} Fold {fold}/{N_FOLDS} =====", flush=True)
    print(pd.DataFrame(counts).to_string(index=False), flush=True)
    scalers = fit_scalers(obj, train_idx, marks)
    with (fold_dir / "scaler.pkl").open("wb") as f:
        pickle.dump(scalers, f)
    save_json({"fit_role": "retained_inner_train" if scheme == "A" else "four_training_folds",
        "gene_ids": [obj["gene_ids"][i] for i in train_idx],
        "valid_token_counts": {m: scalers[m]["n_valid_tokens"] for m in marks}}, fold_dir / "scaler_fit_manifest.json")

    train_generator = torch.Generator().manual_seed(fold_seed)
    train_dl = make_loader(obj, train_idx, marks, scalers, True, train_generator)
    val_dl = make_loader(obj, val_idx, marks, scalers, False)
    model = create_model(marks)
    weights = compute_class_weights(obj["labels"][train_idx].numpy())
    criterion = nn.CrossEntropyLoss(weight=weights)
    optimizer = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=WEIGHT_DECAY)
    best_score = float("inf") if BEST_METRIC == "val_loss" else float("-inf")
    best_epoch, patience_count, start_epoch = -1, 0, 1
    history = []
    checkpoint_path = fold_dir / "last_checkpoint.pt"
    if args.resume and checkpoint_path.exists():
        # This checkpoint is produced locally by this script and contains RNG/optimizer state.
        checkpoint = torch.load(checkpoint_path, map_location="cpu", weights_only=False)
        model.load_state_dict(checkpoint["model"])
        optimizer.load_state_dict(checkpoint["optimizer"])
        history = checkpoint["history"]
        best_score, best_epoch = checkpoint["best_score"], checkpoint["best_epoch"]
        patience_count, start_epoch = checkpoint["patience_count"], checkpoint["epoch"] + 1
        random.setstate(checkpoint["random_state"])
        np.random.set_state(checkpoint["numpy_state"])
        torch.set_rng_state(checkpoint["torch_state"])
        train_generator.set_state(checkpoint["loader_state"])
        print(f"Resuming at epoch {start_epoch}", flush=True)

    for epoch in range(start_epoch, EPOCHS + 1):
        if patience_count >= PATIENCE:
            break
        started = time.monotonic()
        save_json({"status": "training", "scheme": scheme, "fold": fold, "epoch": epoch,
            "completed_epochs": epoch - 1, "updated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z")}, model_dir / "run_status.json")
        print(f"\nFold {fold} Epoch {epoch}/{EPOCHS}", flush=True)
        train_loss = train_one_epoch(model, train_dl, optimizer, criterion, DEVICE, marks)
        val_metrics = evaluate(model, val_dl, criterion, DEVICE, marks)[0]
        row = {"fold": fold, "epoch": epoch, "train_loss": train_loss,
            "val_loss": val_metrics["loss"], "val_acc": val_metrics["acc"],
            "val_macro_f1": val_metrics["macro_f1"], "val_balanced_acc": val_metrics["balanced_acc"],
            "seconds": time.monotonic() - started}
        history.append(row)
        print(f"train_loss={train_loss:.4f} | val_loss={val_metrics['loss']:.4f} | "
              f"val_acc={val_metrics['acc']:.4f} | val_macro_f1={val_metrics['macro_f1']:.4f} | "
              f"seconds={row['seconds']:.1f}", flush=True)
        score = val_metrics["loss"] if BEST_METRIC == "val_loss" else val_metrics["macro_f1"]
        improved = score < best_score if BEST_METRIC == "val_loss" else score > best_score
        if improved:
            best_score, best_epoch, patience_count = score, epoch, 0
            save_checkpoint(model.state_dict(), fold_dir / "best_model.pt")
        else:
            patience_count += 1
        pd.DataFrame(history).to_csv(fold_dir / "history.tsv", sep="\t", index=False)
        save_checkpoint({"model": model.state_dict(), "optimizer": optimizer.state_dict(),
            "epoch": epoch, "best_score": best_score, "best_epoch": best_epoch, "patience_count": patience_count,
            "history": history, "random_state": random.getstate(), "numpy_state": np.random.get_state(),
            "torch_state": torch.get_rng_state(), "loader_state": train_generator.get_state()}, checkpoint_path)
    model.load_state_dict(torch.load(fold_dir / "best_model.pt", map_location="cpu", weights_only=True))
    # A: this is the first and only outer-test pass, after checkpoint selection.
    # B: held-out genes intentionally serve both early stopping and evaluation.
    test_dl = make_loader(obj, test_idx, marks, scalers, False)
    result = evaluate(model, test_dl, criterion, DEVICE, marks)
    frame = save_predictions(result, marks, fold, fold_dir / "predictions.tsv")
    assert frame.gene_id.tolist() == [obj["gene_ids"][i] for i in test_idx]
    metrics = result[0]
    metrics.update({"fold": fold, "best_epoch": best_epoch, "epochs_trained": len(history),
        "best_validation_score": best_score, "best_metric": BEST_METRIC, "scheme": scheme,
        "evaluation": "outer_test" if scheme == "A" else "heldout_used_for_early_stopping"})
    pd.DataFrame(metrics["confusion_matrix"], index=LABEL_NAMES, columns=LABEL_NAMES).to_csv(fold_dir / "confusion_matrix.tsv", sep="\t")
    save_json(metrics, fold_dir / "metrics.json")
    print(f"Best Fold {fold}: epoch={best_epoch}, test_macro_f1={metrics['macro_f1']:.4f}", flush=True)


# =========================
# OOF summary
# =========================
def summarize_scheme(obj, model_dir, split_dir, scheme):
    if not all((model_dir / f"fold_{i:02d}/metrics.json").exists() for i in range(1, 6)):
        return False
    predictions = pd.concat([pd.read_csv(model_dir / f"fold_{i:02d}/predictions.tsv", sep="\t") for i in range(1, 6)], ignore_index=True)
    expected = set(obj["gene_ids"]) if scheme == "A" else set(pd.read_csv(split_dir / "downsampling_manifest.tsv", sep="\t").gene_id)
    assert predictions.gene_id.is_unique and set(predictions.gene_id) == expected
    predictions.to_csv(model_dir / "oof_predictions.tsv", sep="\t", index=False)
    metrics = evaluate_predictions(predictions.true_label.to_numpy(), predictions.pred_label.to_numpy(), predictions[["prob_" + n for n in LABEL_NAMES]].to_numpy())
    metrics["scheme"] = scheme
    metrics["evaluation"] = "pooled_OOF_original_distribution" if scheme == "A" else "OOF_like_downsampled_distribution"
    save_json(metrics, model_dir / "summary_metrics.json")
    pd.DataFrame([{k: v for k, v in metrics.items() if k != "confusion_matrix"}]).to_csv(model_dir / "summary_metrics.tsv", sep="\t", index=False)
    fold_rows = [json.loads((model_dir / f"fold_{i:02d}/metrics.json").read_text()) for i in range(1, 6)]
    fold_frame = pd.DataFrame([{k: v for k, v in r.items() if k != "confusion_matrix"} for r in fold_rows])
    fold_frame.to_csv(model_dir / "fold_metrics.tsv", sep="\t", index=False)
    fold_frame.select_dtypes(include="number").agg(["mean", "std"]).to_csv(model_dir / "fold_metric_summary.tsv", sep="\t")
    pd.DataFrame(metrics["confusion_matrix"], index=LABEL_NAMES, columns=LABEL_NAMES).to_csv(model_dir / "oof_confusion_matrix.tsv", sep="\t")
    save_json({"status": "completed", "scheme": scheme, "n_folds": 5, "n_predictions": len(predictions),
        "macro_f1": metrics["macro_f1"], "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S%z")}, model_dir / "run_status.json")
    print(f"Scheme {scheme} completed: {metrics}", flush=True)
    return True


# =========================
# Main 5-fold CV
# =========================
def main():
    global BATCH_SIZE, EPOCHS, LR, WEIGHT_DECAY, NUM_WORKERS, NUM_THREADS, SEED, PATIENCE, BEST_METRIC
    global D_MODEL, NHEAD, NUM_LAYERS, FF_DIM, DROPOUT, MLP_HIDDEN
    args = parse_args()
    key = args.target_tissue.lower() + "_" + args.target_celltype
    if key != "liver_Hepatocytes":
        raise ValueError("This initial script is scoped to the liver A/B pilot")
    config = yaml.safe_load(CONFIG_FILE.read_text())
    training = config["training"]
    BATCH_SIZE, EPOCHS, LR = training["batch_size"], training["epochs"], training["lr"]
    WEIGHT_DECAY, PATIENCE, SEED = training["weight_decay"], training["patience"], training["seeds"][0]
    model_config = config["model"]
    D_MODEL, NHEAD, NUM_LAYERS = model_config["d_model"], model_config["nhead"], model_config["num_layers"]
    FF_DIM, DROPOUT, MLP_HIDDEN = model_config["ff_dim"], model_config["dropout"], model_config["mlp_hidden"]
    NUM_THREADS, NUM_WORKERS, BEST_METRIC = args.num_threads, args.num_workers, args.best_metric
    torch.set_num_threads(NUM_THREADS)
    torch.set_num_interop_threads(1)
    set_seed(SEED)
    dataset_file = OUT_DIR / "01_processed" / key / "dataset.pt"
    obj = torch.load(dataset_file, map_location="cpu", weights_only=True)
    assert obj["format_version"] == 3 and len(obj["feature_names"]) == 5
    assert obj["feature_schema_sha256"] == file_sha256(OUT_DIR / "00_common/feature_schema.json")
    model_dir = OUT_DIR / "02_pilot" / key / "split_comparison" / SCHEME_NAMES[args.scheme]
    split_dir = model_dir / "splits"
    config["dataset_sha256"] = file_sha256(dataset_file)
    config["actual_settings"] = {
        "device": DEVICE, "batch_size": BATCH_SIZE, "epochs": EPOCHS, "lr": LR,
        "weight_decay": WEIGHT_DECAY, "patience": PATIENCE, "seed": SEED, "best_metric": BEST_METRIC,
        "num_threads": NUM_THREADS, "num_workers": NUM_WORKERS, "model": model_config,
        "torch_version": str(torch.__version__), "python": sys.version,
        "fold_seed_rule": "seed + fold - 1", "loss": "legacy normalized inverse-frequency CrossEntropyLoss"
    }
    print(f"DEVICE={DEVICE}, threads={NUM_THREADS}, workers={NUM_WORKERS}, scheme={args.scheme}", flush=True)
    print(f"Loading {key}: {len(obj['gene_ids'])} genes; {obj['marks']}", flush=True)
    if args.smoke_test:
        from validate_training_v3 import smoke_test
        smoke_test(obj, split_dir, args.scheme, config)
        return
    try:
        for fold in args.folds:
            if fold not in range(1, 6):
                raise ValueError("Fold must be 1..5")
            run_fold(obj, split_dir, model_dir, args.scheme, fold, config, args)
        summarize_scheme(obj, model_dir, split_dir, args.scheme)
    except Exception as e:
        save_json({"status": "failed", "scheme": args.scheme, "error": repr(e),
            "updated_at": time.strftime("%Y-%m-%dT%H:%M:%S%z")}, model_dir / "run_status.json")
        raise


if __name__ == "__main__":
    main()

