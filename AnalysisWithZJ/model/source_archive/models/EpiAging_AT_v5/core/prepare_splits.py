"""Freeze V4 outer tests and stratified inner train/validation splits."""
import json
import pickle
import shutil
from collections import Counter

import numpy as np
from sklearn.model_selection import train_test_split
from common import *

ROLES = ("train", "validation", "test")


def same_scalers(observed, expected):
    assert set(observed) == set(expected) == set(v4.MARKS)
    for mark in v4.MARKS:
        assert set(observed[mark]) == set(expected[mark])
        assert observed[mark]["n_valid_tokens"] == expected[mark]["n_valid_tokens"]
        for name in ("mean", "std"):
            assert np.array_equal(observed[mark][name], expected[mark][name]), (mark, name)


def validate_splits(obj=None):
    frame = read_cohort()
    all_test = []
    for fold in range(1, 6):
        roles = {role: read_role(fold, role) for role in ROLES}
        ids = {role: set(table.gene_id) for role, table in roles.items()}
        assert all(len(ids[role]) == len(roles[role]) for role in ROLES)
        assert all(ids[a].isdisjoint(ids[b]) for a in ROLES for b in ROLES if a < b)
        assert set.union(*ids.values()) == set(frame.gene_id)
        assert ids["test"] == set(frame.loc[frame.fold == fold, "gene_id"])
        assert all(set(roles[role].label) == {0, 1, 2} for role in ROLES)
        for role, table in roles.items():
            source = frame.set_index("gene_id").loc[table.gene_id]
            assert source.dataset_index.tolist() == table.dataset_index.tolist()
            assert source.label.tolist() == table.label.tolist()
            assert table.outer_fold.eq(fold).all()
        v4pred = pd.read_csv(V4_FULL / f"fold_{fold:02d}/predictions.tsv.gz", sep="\t")
        assert ids["test"] == set(v4pred.gene_id)
        assert dict(zip(roles["test"].gene_id, roles["test"].label)) == dict(zip(v4pred.gene_id, v4pred.true_label))
        split_config = json.loads((split_path(fold) / "split_config.json").read_text())
        assert split_config["split_seed"] == CONFIG["split_seed"]
        assert split_config["scaler_fit_gene_ids_sha256"] == sha(split_path(fold) / "train_gene_ids.tsv")
        assert split_config["scaler_sha256"] == sha(split_path(fold) / "scaler.pkl")
        if obj is not None:
            for role, table in roles.items():
                assert [obj["gene_ids"][i] for i in table.dataset_index] == table.gene_id.tolist()
                assert obj["labels"][table.dataset_index.tolist()].tolist() == table.label.tolist()
            fitted = core.fit_scalers(obj, roles["train"].dataset_index.tolist(), v4.MARKS)
            with (split_path(fold) / "scaler.pkl").open("rb") as stream:
                same_scalers(pickle.load(stream), fitted)
        all_test.extend(roles["test"].gene_id.tolist())
    assert len(all_test) == len(frame) and set(all_test) == set(frame.gene_id)
    assert len(set(all_test)) == len(frame)
    return dict(status="passed", cohort_size=len(frame), test_fold_sizes=[
        len(read_role(fold, "test")) for fold in range(1, 6)])


def main():
    setup()
    check_execution()
    cohort = ROOT / "cohort" / "cohort.tsv"
    cohort.parent.mkdir(parents=True, exist_ok=True)
    if cohort.exists():
        assert sha(cohort) == sha(V4_COHORT), "Existing cohort differs from frozen V4 source"
    else:
        shutil.copy2(V4_COHORT, cohort)
    frame = read_cohort()
    obj = v4.load_dataset(CELL)
    assert frame.gene_id.tolist() == sorted(frame.gene_id.tolist())
    assert [obj["gene_ids"][i] for i in frame.dataset_index] == frame.gene_id.tolist()
    assert obj["labels"][frame.dataset_index.tolist()].tolist() == frame.label.tolist()
    validation = dict(status="passed", source=str(V4_COHORT), sha256=sha(V4_COHORT),
                      n_genes=len(frame), classes={str(k): int(v) for k, v in Counter(frame.label).items()})
    write_json(ROOT / "cohort" / "validation.json", validation, frozen=True)
    for fold in range(1, 6):
        dev = frame.loc[frame.fold != fold]
        test = frame.loc[frame.fold == fold]
        train_idx, val_idx = train_test_split(
            dev.index.to_numpy(), test_size=CONFIG["inner_validation_fraction"],
            stratify=dev.label.to_numpy(), random_state=CONFIG["split_seed"])
        train = frame.loc[sorted(train_idx)]
        val = frame.loc[sorted(val_idx)]
        counts = []
        for role, table in (("train", train), ("validation", val), ("test", test)):
            out = table[["gene_id", "dataset_index", "label"]].copy()
            out["outer_fold"] = fold
            out["role"] = role
            write_tsv(split_path(fold) / f"{role}_gene_ids.tsv", out, frozen=True)
            for label in (0, 1, 2):
                counts.append(dict(role=role, label=label, n=int((out.label == label).sum())))
        write_tsv(split_path(fold) / "class_counts.tsv", pd.DataFrame(counts), frozen=True)
        scalers = core.fit_scalers(obj, train.dataset_index.tolist(), v4.MARKS)
        scaler_path = split_path(fold) / "scaler.pkl"
        if scaler_path.exists():
            with scaler_path.open("rb") as stream:
                same_scalers(pickle.load(stream), scalers)
        else:
            with scaler_path.open("xb") as stream:
                pickle.dump(scalers, stream)
        write_json(split_path(fold) / "split_config.json",
                   dict(protocol=PROTOCOL, fold=fold, split_seed=CONFIG["split_seed"],
                        validation_fraction_of_development=CONFIG["inner_validation_fraction"],
                        scaler_fit_gene_ids_sha256=sha(split_path(fold) / "train_gene_ids.tsv"),
                        scaler_sha256=sha(scaler_path),
                        role_sizes={role: len(table) for role, table in
                                    (("train", train), ("validation", val), ("test", test))}), frozen=True)
    result = validate_splits(obj)
    write_json(ROOT / "cohort" / "split_validation.json", result, frozen=True)
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    main()
