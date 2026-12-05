"""Paired gene-level comparison with frozen V5 Full and historical V4."""
import argparse
import json

import pandas as pd

from common import (METHODS, context, metrics_from_predictions, sha,
                    write_json, write_tsv)
from summarize import summarize


def compare(ctx, method):
    assert method in METHODS
    summarize(ctx, method)
    pair_parts, rows = [], []
    pooled = {"baseline": [], "v5_full": [], "v4": []}
    for fold in range(1, 6):
        baseline = pd.read_csv(ctx.fold_root(method, fold) /
                               "test_predictions.tsv.gz", sep="\t")
        full = pd.read_csv(ctx.full / f"fold_{fold:02d}" /
                           "test_predictions.tsv.gz", sep="\t")
        old = pd.read_csv(ctx.v4_full / f"fold_{fold:02d}" /
                          "predictions.tsv.gz", sep="\t")
        assert baseline.gene_id.tolist() == full.gene_id.tolist()
        old = old.set_index("gene_id").loc[baseline.gene_id].reset_index()
        assert baseline.true_label.tolist() == full.true_label.tolist()
        assert baseline.true_label.tolist() == old.true_label.tolist()
        pair = pd.DataFrame(dict(
            gene_id=baseline.gene_id, fold=fold, true_label=baseline.true_label,
            baseline_pred=baseline.pred_label, v5_full_pred=full.pred_label,
            v4_pred=old.pred_label))
        for name in ("baseline", "v5_full", "v4"):
            pair[f"{name}_correct"] = pair[f"{name}_pred"].eq(pair.true_label)
        pair_parts.append(pair)
        for name, frame in (("baseline", baseline), ("v5_full", full), ("v4", old)):
            scores = metrics_from_predictions(frame, str(ctx.v4_code))
            rows.append(dict(celltype=ctx.cell, method=method, fold=fold,
                             model=name, n=len(frame), acc=scores["acc"],
                             macro_f1=scores["macro_f1"],
                             balanced_acc=scores["balanced_acc"]))
            pooled[name].append(frame)
    for name, frames in pooled.items():
        frame = pd.concat(frames, ignore_index=True)
        scores = metrics_from_predictions(frame, str(ctx.v4_code))
        rows.append(dict(celltype=ctx.cell, method=method, fold="pooled",
                         model=name, n=len(frame), acc=scores["acc"],
                         macro_f1=scores["macro_f1"],
                         balanced_acc=scores["balanced_acc"]))
    table = pd.DataFrame(rows)
    deltas = []
    for fold in list(range(1, 6)) + ["pooled"]:
        group = table[table.fold == fold].set_index("model")
        for reference in ("v5_full", "v4"):
            deltas.append(dict(
                celltype=ctx.cell, method=method, fold=fold, reference=reference,
                n=int(group.loc["baseline", "n"]),
                delta_acc=float(group.loc["baseline", "acc"] -
                                group.loc[reference, "acc"]),
                delta_macro_f1=float(group.loc["baseline", "macro_f1"] -
                                     group.loc[reference, "macro_f1"]),
                delta_balanced_acc=float(group.loc["baseline", "balanced_acc"] -
                                        group.loc[reference, "balanced_acc"])))
    out = ctx.root / "comparison" / method.replace("/", "_")
    write_tsv(out / "paired_predictions.tsv.gz", pd.concat(pair_parts, ignore_index=True))
    write_tsv(out / "metrics.tsv", table)
    write_tsv(out / "deltas.tsv", pd.DataFrame(deltas))
    receipt = dict(status="passed", celltype=ctx.cell, method=method,
                   genes=len(pd.concat(pair_parts, ignore_index=True)),
                   paired_sha256=sha(out / "paired_predictions.tsv.gz"),
                   metrics_sha256=sha(out / "metrics.tsv"),
                   deltas_sha256=sha(out / "deltas.tsv"),
                   caveat="V4 RF and single used the full outer development for training; V5 uses inner train only.")
    write_json(out / "validation.json", receipt)
    return receipt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--method", choices=METHODS, required=True)
    args = parser.parse_args()
    print(json.dumps(compare(context(), args.method), sort_keys=True))


if __name__ == "__main__":
    main()
