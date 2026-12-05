"""Remote Top30 baseline summary figures from already accepted tables."""
from datetime import datetime, timezone
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

import runtime as rt


def plot():
    rt.require_approval("aggregate", rt.CELLS, 1)
    receipt = json.loads((rt.RESULT / "validation" / "top30_baseline_aggregate.json").read_text())
    assert receipt["status"] == "passed"
    means = pd.read_csv(rt.RESULT / "summary" / "baseline_top30_method_means.tsv",
                        sep="\t")
    deltas = pd.read_csv(rt.RESULT / "summary" / "comparison" /
                         "baseline_paired_deltas.tsv", sep="\t")
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    labels = [method.replace("single/", "") for method in means.method]
    fig, ax = plt.subplots(figsize=(10, 4.4))
    ax.bar(labels, means.macro_f1)
    ax.set(ylabel="Mean cell Macro F1", title="V5 Top30 RF and single baselines")
    ax.tick_params(axis="x", rotation=35)
    fig.tight_layout()
    root = rt.RESULT / "plots"
    root.mkdir(parents=True, exist_ok=True)
    first = root / f"v5_top30_baseline_mean_macro_f1_{stamp}.png"
    fig.savefig(first, dpi=180)
    plt.close(fig)
    pooled = deltas[deltas.fold.astype(str) == "pooled"]
    average = pooled.groupby(["method", "reference"]).delta_macro_f1.mean().unstack()
    average = average.loc[list(rt.METHODS)]
    fig, ax = plt.subplots(figsize=(10, 4.4))
    average.plot.bar(ax=ax)
    ax.set(ylabel="Mean paired Macro F1 difference",
           title="Baseline minus V5 Full or V4, paired by cell and gene")
    ax.axhline(0, color="black", linewidth=0.8)
    ax.tick_params(axis="x", rotation=35)
    fig.tight_layout()
    second = root / f"v5_top30_baseline_paired_macro_f1_{stamp}.png"
    fig.savefig(second, dpi=180)
    plt.close(fig)
    return dict(status="passed", figures=[str(first), str(second)])


if __name__ == "__main__":
    print(json.dumps(plot(), sort_keys=True))
