"""Remote summary figures for five training curves and independent test."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from common import ROOT, check_execution

def main():
    check_execution()
    summary = ROOT / "summary"
    figures = summary / "figures"
    figures.mkdir(parents=True, exist_ok=True)
    gaps = pd.read_csv(summary / "validation_test_gap.tsv", sep="\t")
    fig, axes = plt.subplots(5, 1, figsize=(11, 17), sharex=True, constrained_layout=True)
    for fold, ax in enumerate(axes, 1):
        hist = pd.read_csv(ROOT / "folds" / f"fold_{fold:02d}/history.tsv", sep="\t")
        row = gaps.loc[gaps.fold == fold].iloc[0]
        train_line, = ax.plot(hist.epoch, hist.train_loss, color="#1f77b4", label="Train loss")
        val_line, = ax.plot(hist.epoch, hist.val_loss, color="#d62728", label="Validation loss")
        twin = ax.twinx()
        f1_line, = twin.plot(hist.epoch, hist.val_macro_f1, color="#2ca02c", label="Validation Macro-F1")
        ax.axvline(row.best_epoch, color="#9467bd", linestyle="--")
        ax.axvline(row.stop_epoch, color="#555555", linestyle=":")
        ax.set_title(f"Fold {fold}: best epoch {row.best_epoch}; stop epoch {row.stop_epoch} ({row.stop_reason})",
                     loc="left", fontsize=11)
        ax.set_ylabel("Weighted loss")
        twin.set_ylabel("Macro-F1")
        twin.set_ylim(0, 1)
        if fold == 1:
            ax.legend([train_line, val_line, f1_line],
                      ["Train loss", "Validation loss", "Validation Macro-F1"],
                      loc="upper right", frameon=False)
    axes[-1].set_xlabel("Epoch")
    fig.suptitle("V5 Full Transformer | colon epithelial | five-fold training", fontsize=15)
    fig.savefig(figures / "training_curves_20260922.png", dpi=180)
    plt.close(fig)

    comp = pd.read_csv(summary / "v4_v5_comparison.tsv", sep="\t")
    pooled = comp.loc[comp.fold.astype(str) == "pooled"].iloc[0]
    matrices = json.loads((summary / "pooled_confusion_matrices.json").read_text())
    fig, axes = plt.subplots(2, 2, figsize=(13, 10), constrained_layout=True)
    x = np.arange(3)
    axes[0, 0].bar(x - .18, [pooled.v4_acc, pooled.v4_macro_f1, pooled.v4_balanced_acc],
                   .36, label="V4 reused held-out", color="#6b8cae")
    axes[0, 0].bar(x + .18, [pooled.v5_acc, pooled.v5_macro_f1, pooled.v5_balanced_acc],
                   .36, label="V5 independent test", color="#d48954")
    axes[0, 0].set_xticks(x, ["Accuracy", "Macro-F1", "Balanced accuracy"])
    axes[0, 0].set_ylim(0, 1)
    axes[0, 0].set_title("Pooled 707-gene scores")
    axes[0, 0].legend(frameon=False)
    axes[0, 1].bar(gaps.fold, gaps.validation_minus_test_macro_f1, color="#529b7c")
    axes[0, 1].axhline(0, color="black", linewidth=.8)
    axes[0, 1].set_xticks(range(1, 6))
    axes[0, 1].set_xlabel("Outer fold")
    axes[0, 1].set_ylabel("Validation minus test Macro-F1")
    axes[0, 1].set_title("Generalization gap")
    for ax, key, title in ((axes[1, 0], "v4", "V4 held-out confusion"),
                           (axes[1, 1], "v5", "V5 independent test confusion")):
        values = np.asarray(matrices[key])
        ax.imshow(values, cmap="Blues")
        ax.set_xticks(range(3), ["unchanged", "up", "down"])
        ax.set_yticks(range(3), ["unchanged", "up", "down"])
        ax.set_xlabel("Predicted")
        ax.set_ylabel("True")
        ax.set_title(title)
        for i in range(3):
            for j in range(3):
                ax.text(j, i, str(values[i, j]), ha="center", va="center",
                        color="white" if values[i, j] > values.max() * .55 else "black")
    fig.suptitle("V5 Full Transformer | independent test and V4 comparison", fontsize=15)
    fig.savefig(figures / "test_v4_comparison_20260922.png", dpi=180)
    plt.close(fig)

if __name__ == "__main__":
    main()
