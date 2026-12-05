"""Aggregate 30 independently validated cell baselines; never evaluate models."""
import json
import sys

import pandas as pd

import runtime as rt

sys.path.insert(0, str(rt.BASELINE))
from common import sha, write_json, write_tsv


def aggregate():
    rt.require_approval("aggregate", rt.CELLS, 1)
    rows, deltas = [], []
    for cell in rt.CELLS:
        root = rt.cell_root(cell)
        cell_validation = json.loads((root / "summary" / "baseline_validation.json").read_text())
        assert cell_validation["status"] == "passed"
        assert cell_validation["method_count"] == len(rt.METHODS)
        for method in rt.METHODS:
            summary = root / method / "summary"
            validation = json.loads((summary / "validation.json").read_text())
            assert validation["status"] == "passed" and validation["method"] == method
            assert validation["oof_sha256"] == sha(summary / "test_oof_predictions.tsv.gz")
            scores = json.loads((summary / "pooled_metrics.json").read_text())
            rows.append(dict(celltype=cell, method=method, n_genes=validation["genes"],
                             acc=scores["acc"], macro_f1=scores["macro_f1"],
                             balanced_acc=scores["balanced_acc"]))
            comparison = root / "comparison" / method.replace("/", "_")
            comparison_validation = json.loads((comparison / "validation.json").read_text())
            assert comparison_validation["status"] == "passed"
            table = pd.read_csv(comparison / "deltas.tsv", sep="\t")
            selected = table[table.fold.astype(str) == "pooled"]
            assert len(selected) == 2
            deltas.extend(selected.to_dict("records"))
    table = pd.DataFrame(rows)
    assert len(table) == 30 * len(rt.METHODS)
    assert table[["celltype", "method"]].duplicated().sum() == 0
    write_tsv(rt.RESULT / "summary" / "baseline_top30_methods.tsv", table)
    write_tsv(rt.RESULT / "summary" / "rf_full" / "top30_metrics.tsv",
              table[table.method == "rf_full"].reset_index(drop=True))
    write_tsv(rt.RESULT / "summary" / "single" / "top30_metrics.tsv",
              table[table.method.str.startswith("single/")].reset_index(drop=True))
    delta_table = pd.DataFrame(deltas)
    assert len(delta_table) == 30 * len(rt.METHODS) * 2
    write_tsv(rt.RESULT / "summary" / "comparison" / "baseline_paired_deltas.tsv",
              delta_table)
    mean = table.groupby("method")[["acc", "macro_f1", "balanced_acc"]].mean().reset_index()
    write_tsv(rt.RESULT / "summary" / "baseline_top30_method_means.tsv", mean)
    receipt = dict(status="passed", cells=30, methods=len(rt.METHODS),
                   cell_method_rows=len(table), folds=30 * len(rt.METHODS) * 5,
                   genes_per_method=int(table[table.method == "rf_full"].n_genes.sum()),
                   summary_sha256=sha(rt.RESULT / "summary" / "baseline_top30_methods.tsv"),
                   paired_sha256=sha(rt.RESULT / "summary" / "comparison" /
                                     "baseline_paired_deltas.tsv"))
    assert receipt["genes_per_method"] == 67725
    write_json(rt.RESULT / "validation" / "top30_baseline_aggregate.json", receipt)
    return receipt


if __name__ == "__main__":
    print(json.dumps(aggregate(), sort_keys=True))
