"""Read-only audit of the frozen V4 Top30 cohorts and Full outer-test genes."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path
from sklearn.model_selection import train_test_split

PROJECT = Path("/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model")
V4_CODE = PROJECT / "code/models/EpiAging_AT_v4"
V4_ROOT = PROJECT / "output/EpiAging_AT_v4/Top30_results"
LAUNCHER = PROJECT / "code/models/v5_launchers/top30_full_20260923"
CONFIG = json.loads((LAUNCHER / "configs/top30_full.yaml").read_text())
TOP30 = json.loads((V4_CODE / "configs/top30.yaml").read_text())["celltypes"]


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def audit_cell(cell):
    entry = V4_ROOT / "celltypes" / cell
    assert entry.is_dir(), entry
    run_root = entry.resolve().parents[1]
    cohort_path = run_root / "cohorts" / cell / "cohort.tsv"
    cohort = read_tsv(cohort_path)
    assert cohort and len({r["gene_id"] for r in cohort}) == len(cohort)
    assert {int(r["label"]) for r in cohort} == {0, 1, 2}
    assert {int(r["fold"]) for r in cohort} == {1, 2, 3, 4, 5}
    source = PROJECT / "output/EpiAging_AT_v3_dual5fold/01_processed" / cell
    assert (source / "dataset.pt").is_file()
    assert (source / "gene_metadata.tsv").is_file()
    counts = Counter(int(r["label"]) for r in cohort)
    by_fold = []
    inner_minimum = None
    for fold in range(1, 6):
        expected = {r["gene_id"]: int(r["label"])
                    for r in cohort if int(r["fold"]) == fold}
        assert expected and set(expected.values()) == {0, 1, 2}
        pred_path = entry / "full" / f"fold_{fold:02d}" / "predictions.tsv.gz"
        pred = read_tsv(pred_path)
        actual = {r["gene_id"]: int(r["true_label"]) for r in pred}
        assert len(actual) == len(pred) == len(expected)
        assert actual == expected, (cell, fold)
        by_fold.append(len(expected))
        development = [r for r in cohort if int(r["fold"]) != fold]
        train_idx, validation_idx = train_test_split(
            list(range(len(development))),
            test_size=CONFIG["inner_validation_fraction"],
            stratify=[int(r["label"]) for r in development],
            random_state=CONFIG["split_seed"])
        train_labels = Counter(int(development[i]["label"]) for i in train_idx)
        validation_labels = Counter(int(development[i]["label"]) for i in validation_idx)
        assert set(train_labels) == set(validation_labels) == {0, 1, 2}
        fold_minimum = min(*train_labels.values(), *validation_labels.values())
        inner_minimum = fold_minimum if inner_minimum is None else min(
            inner_minimum, fold_minimum)
    return dict(celltype=cell, n=len(cohort), class_counts=dict(sorted(counts.items())),
                test_fold_sizes=by_fold, inner_min_class_count=inner_minimum,
                v4_run_root=str(run_root),
                cohort_path=str(cohort_path), cohort_sha256=sha(cohort_path))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell", choices=TOP30)
    args = parser.parse_args()
    assert len(TOP30) == len(set(TOP30)) == 30
    assert sha(V4_CODE / "configs/top30.yaml") == CONFIG["v4_top30_config_sha256"]
    assert sha(V4_CODE / "configs/model_v4.yaml") == CONFIG["v4_model_config_sha256"]
    cells = [args.cell] if args.cell else TOP30
    results = [audit_cell(cell) for cell in cells]
    print(json.dumps(dict(status="passed", cells=len(results), results=results),
                     ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
