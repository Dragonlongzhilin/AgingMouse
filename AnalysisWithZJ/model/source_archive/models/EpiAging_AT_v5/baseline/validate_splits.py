"""Read-only validation of an existing V5 Full cohort and its five frozen splits."""
import argparse
import json

import numpy as np
import pandas as pd

from common import MARKS, context, indices, load_dataset, sha


def validate_cell(ctx, check_dataset=False):
    frame = pd.read_csv(ctx.cohort, sep="\t")
    assert frame.gene_id.is_unique and len(frame)
    assert set(frame.label) == {0, 1, 2}
    assert set(frame.fold) == {1, 2, 3, 4, 5}
    assert sha(ctx.cohort) == sha(ctx.v4_cohort)
    obj = load_dataset(str(ctx.dataset), str(ctx.v4_code), str(ctx.schema)) if check_dataset else None
    all_test = []
    for fold in range(1, 6):
        roles = {role: ctx.role(fold, role)
                 for role in ("train", "validation", "test")}
        ids = {role: set(table.gene_id) for role, table in roles.items()}
        assert all(ids[a].isdisjoint(ids[b]) for a in ids for b in ids if a < b)
        assert set.union(*ids.values()) == set(frame.gene_id)
        assert ids["test"] == set(frame.loc[frame.fold == fold, "gene_id"])
        for role, table in roles.items():
            assert set(table.label) == {0, 1, 2}
            source = frame.set_index("gene_id").loc[table.gene_id]
            assert source.dataset_index.tolist() == table.dataset_index.tolist()
            assert source.label.tolist() == table.label.tolist()
            if obj is not None:
                assert [obj["gene_ids"][i] for i in indices(ctx, fold, role)] == table.gene_id.tolist()
                assert obj["labels"][indices(ctx, fold, role)].tolist() == table.label.tolist()
        split = ctx.split(fold)
        cfg = json.loads((split / "split_config.json").read_text())
        assert cfg["scaler_fit_gene_ids_sha256"] == sha(split / "train_gene_ids.tsv")
        assert cfg["scaler_sha256"] == sha(split / "scaler.pkl")
        assert cfg["role_sizes"] == {role: len(table) for role, table in roles.items()}
        full_dir = ctx.full / f"fold_{fold:02d}"
        full_sig = json.loads((full_dir / "signature.json").read_text())
        assert full_sig["cohort_sha256"] == sha(ctx.cohort)
        assert full_sig["scaler_sha256"] == sha(split / "scaler.pkl")
        assert full_sig["split_sha256"] == {
            role: sha(split / f"{role}_gene_ids.tsv") for role in roles}
        full_receipt = json.loads((full_dir / "test_evaluation_receipt.json").read_text())
        assert full_receipt["predictions_sha256"] == sha(full_dir / "test_predictions.tsv.gz")
        assert full_receipt["metrics_sha256"] == sha(full_dir / "test_metrics.json")
        full = pd.read_csv(full_dir / "test_predictions.tsv.gz", sep="\t")
        old = pd.read_csv(ctx.v4_full / f"fold_{fold:02d}/predictions.tsv.gz", sep="\t")
        assert full.gene_id.tolist() == roles["test"].gene_id.tolist()
        assert set(old.gene_id) == ids["test"]
        assert dict(zip(old.gene_id, old.true_label)) == dict(zip(full.gene_id, full.true_label))
        assert roles["test"].label.tolist() == full.true_label.tolist()
        all_test.extend(full.gene_id.tolist())
    assert len(all_test) == len(frame) == len(set(all_test))
    assert set(all_test) == set(frame.gene_id)
    return dict(status="passed", celltype=ctx.cell, genes=len(frame), folds=5,
                marks=list(MARKS), dataset_verified=bool(check_dataset))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check-dataset", action="store_true")
    args = parser.parse_args()
    ctx = context()
    result = validate_cell(ctx, check_dataset=args.check_dataset)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
