"""Per-cell baseline summary figure; generated only after test receipts are complete."""
import argparse
from datetime import datetime, timezone

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from common import METHODS, context
from compare import compare


def plot(ctx, method):
    comparison = ctx.root / "comparison" / method.replace("/", "_")
    if not (comparison / "validation.json").is_file():
        compare(ctx, method)
    summary = ctx.method_root(method) / "summary"
    fold = pd.read_csv(summary / "fold_summary.tsv", sep="\t")
    delta = pd.read_csv(ctx.root / "comparison" / method.replace("/", "_") /
                        "deltas.tsv", sep="\t")
    delta = delta[delta.fold.astype(str) != "pooled"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8))
    x = fold.fold.to_numpy()
    axes[0].plot(x, fold.validation_macro_f1, "o-", label="Validation")
    axes[0].plot(x, fold.macro_f1, "o-", label="Outer test")
    axes[0].set(xlabel="Fold", ylabel="Macro F1", title=f"{ctx.cell}: {method}")
    axes[0].legend()
    for reference, group in delta.groupby("reference"):
        axes[1].plot(group.fold.astype(int), group.delta_macro_f1, "o-",
                     label=f"vs {reference}")
    axes[1].axhline(0, color="black", linewidth=0.8)
    axes[1].set(xlabel="Fold", ylabel="Paired Macro F1 difference")
    axes[1].legend()
    fig.tight_layout()
    folder = summary / "figures"
    folder.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    path = folder / f"v5_baseline_{method.replace('/', '_')}_{ctx.cell}_{stamp}.png"
    fig.savefig(path, dpi=180)
    plt.close(fig)
    return path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=METHODS, required=True)
    args = parser.parse_args()
    print(plot(context(), args.method))


if __name__ == "__main__":
    main()
