"""Validate all six masking methods and five folds of one cell."""
import argparse
import json

import pandas as pd

from common import (CELLS, MARKS, cell_root, cohort,
                    metrics_from_predictions, mask_fold, role, sha,
                    verify_full_cell, write_json)
from evaluate_masking import validate_saved
from evaluate_test_once import completed


def validate(cell, write_receipt=False):
    split = verify_full_cell(cell, check_dataset=False)
    methods = []
    for mark in MARKS:
        parts = []
        receipts = {}
        for fold in range(1, 6):
            validate_saved(cell, mark, fold)
            assert completed(cell, mark, fold)
            out = mask_fold(cell, mark, fold)
            part = pd.read_csv(out / "test_predictions.tsv.gz", sep="\t")
            expected = role(cell, fold, "test")
            assert part.gene_id.tolist() == expected.gene_id.tolist()
            assert part.true_label.tolist() == expected.label.tolist()
            parts.append(part)
            receipts[f"fold_{fold:02d}"] = sha(
                out / "test_evaluation_receipt.json")
        oof = pd.concat(parts, ignore_index=True)
        assert len(oof) == split["genes"] and oof.gene_id.is_unique
        expected_ids = set(pd.read_csv(cohort(cell), sep="\t").gene_id)
        assert set(oof.gene_id) == expected_ids
        metrics = metrics_from_predictions(oof)
        methods.append(dict(method="masking/" + mark, folds=5,
                            genes=len(oof), pooled_metrics=metrics,
                            test_receipt_sha256=receipts))
    result = dict(status="passed", celltype=cell, methods=methods,
                  method_count=6, test_conditions=30, genes=split["genes"],
                  no_images=True, no_lomo=True, no_comparison=True,
                  no_top30_summary=True)
    if write_receipt:
        write_json(cell_root(cell) / "masking/validation.json", result)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell", required=True, choices=CELLS)
    parser.add_argument("--write-receipt", action="store_true")
    args = parser.parse_args()
    print(json.dumps(validate(args.cell, args.write_receipt),
                     sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
