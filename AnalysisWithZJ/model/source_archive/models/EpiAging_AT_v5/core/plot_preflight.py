"""Summarize a validated single-cell preflight in one remote image."""
import json
from datetime import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import CELL, ROOT, check_execution
from prepare_splits import validate_splits


def main():
    check_execution()
    status = validate_splits()
    assert status["status"] == "passed"
    roles = ("train", "validation", "test")
    colors = ("#607d9d", "#7ba56c", "#d69565")
    labels = ("unchanged", "up", "down")
    fig, ax = plt.subplots(figsize=(13, 7), constrained_layout=True)
    x = np.arange(1, 6)
    width = 0.25
    for offset, role in enumerate(roles):
        positions = x + (offset - 1) * width
        bottom = np.zeros(5)
        for label, color, name in zip(range(3), colors, labels):
            counts = []
            for fold in range(1, 6):
                table = pd.read_csv(ROOT / "splits" / f"fold_{fold:02d}" / "class_counts.tsv", sep="\t")
                counts.append(int(table.loc[(table.role == role) & (table.label == label), "n"].iloc[0]))
            values = np.array(counts)
            ax.bar(positions, values, width, bottom=bottom, color=color,
                   label=name if offset == 0 else None)
            bottom += values
        for position, total in zip(positions, bottom):
            ax.text(position, total + 3, str(int(total)), ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x, [f"Fold {fold}" for fold in x])
    ax.set_ylabel("Genes")
    ax.set_title(f"V5 Top30 Full preflight | {CELL} | {status['cohort_size']} genes")
    ax.legend(title="Class", frameon=False, loc="upper right")
    ax.text(0.01, -0.1, "Within each fold: train, validation, test (left to right); all three classes present.\n"
            "Outer test genes and labels match V4 Full in all five folds; scalers refit on train only.",
            transform=ax.transAxes, fontsize=9)
    output = ROOT / "plots/preflight"
    output.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S_%f")
    path = output / f"v5_top30_full_{CELL}_preflight_{stamp}.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    print(json.dumps({"status": "passed", "figure": str(path), "cohort_size": status["cohort_size"]}))


if __name__ == "__main__":
    main()
