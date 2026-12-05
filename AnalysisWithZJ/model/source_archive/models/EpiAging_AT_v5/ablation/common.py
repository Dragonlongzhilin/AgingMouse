"""Frozen V5 Full inputs and per-cell masking result helpers."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import pickle
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import torch

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[3]
LAUNCHER = PROJECT / "code/models/v5_launchers/top30_ablation"
CONFIG_PATH = LAUNCHER / "configs/top30_ablation.json"
CONFIG = json.loads(CONFIG_PATH.read_text())
ROOT = Path(CONFIG["result_root"])
V4_ROOT = Path(CONFIG["v4_result_root"])
V4_CODE = Path(CONFIG["v4_code"])
MODEL_CONFIG = Path(CONFIG["model_config"])
CELL_SOURCE = Path(CONFIG["celltypes_source"])
SCHEMA = Path(CONFIG["feature_schema"])
DATASET_ROOT = Path(CONFIG["dataset_root"])
MARKS = tuple(CONFIG["marks"])
CELLS = tuple(json.loads(CELL_SOURCE.read_text())["celltypes"])
PROBS = ("prob_unchanged", "prob_up", "prob_down")
PROTOCOL = CONFIG["protocol"]


@lru_cache(maxsize=None)
def sha(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def source_digest(directory: Path, suffixes: set[str]) -> str:
    entries = {str(p.relative_to(directory)): sha(p)
               for p in sorted(directory.rglob("*"))
               if p.is_file() and p.suffix in suffixes}
    return hashlib.sha256(json.dumps(entries, sort_keys=True).encode()).hexdigest()


def check_static() -> None:
    assert len(CELLS) == len(set(CELLS)) == 30
    assert MARKS == ("H3K27ac", "H3K4me3", "H3K4me1",
                     "H3K36me3", "H3K27me3", "H3K9me3")
    assert sha(CELL_SOURCE) == CONFIG["celltypes_source_sha256"]
    assert sha(MODEL_CONFIG) == CONFIG["model_config_sha256"]
    assert sha(SCHEMA) == CONFIG["feature_schema_sha256"]
    assert json.loads(MODEL_CONFIG.read_text())["marks"] == list(MARKS)
    assert CONFIG["protocol"] == "nested_outer_test_inner_validation_v5"
    assert CONFIG["scope"] == "top30_masking_only"
    assert all(CONFIG[key] for key in ("no_images", "no_lomo",
                                       "no_comparison", "no_top30_summary"))
    assert ROOT.is_dir() and DATASET_ROOT.is_dir() and V4_ROOT.is_dir()


def setup() -> None:
    model_cfg = json.loads(MODEL_CONFIG.read_text())
    assert model_cfg["device"] == "cpu"
    torch.set_num_threads(model_cfg["num_threads"])
    torch.set_num_interop_threads(1)


def cell_root(cell: str) -> Path:
    assert cell in CELLS
    return ROOT / "run_records/top30" / cell


def dataset(cell: str) -> Path:
    assert cell in CELLS
    return DATASET_ROOT / cell / "dataset.pt"


def v4_entry(cell: str) -> Path:
    assert cell in CELLS
    return V4_ROOT / "celltypes" / cell


def cohort(cell: str) -> Path:
    return cell_root(cell) / "cohort/cohort.tsv"


def split(cell: str, fold: int) -> Path:
    assert fold in range(1, 6)
    return cell_root(cell) / "splits" / f"fold_{fold:02d}"


def full_fold(cell: str, fold: int) -> Path:
    return cell_root(cell) / "full" / f"fold_{fold:02d}"


def mask_fold(cell: str, mark: str, fold: int) -> Path:
    assert mark in MARKS
    return cell_root(cell) / "masking" / mark / f"fold_{fold:02d}"


def role(cell: str, fold: int, name: str) -> pd.DataFrame:
    assert name in {"train", "validation", "test"}
    frame = pd.read_csv(split(cell, fold) / f"{name}_gene_ids.tsv", sep="\t")
    assert frame.role.eq(name).all() and frame.outer_fold.eq(fold).all()
    assert frame.gene_id.is_unique
    return frame


@lru_cache(maxsize=1)
def v4():
    sys.path.insert(1, str(V4_CODE))
    spec = importlib.util.spec_from_file_location("_masking_v4_common",
                                                   V4_CODE / "common.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    assert tuple(module.MARKS) == MARKS
    return module


def load_dataset(cell: str):
    obj = v4().load_dataset(cell)
    assert tuple(obj["marks"]) == MARKS
    assert sha(dataset(cell)) == sha(v4().source_paths(cell)["dataset"])
    return obj


def scalers(cell: str, fold: int):
    with (split(cell, fold) / "scaler.pkl").open("rb") as stream:
        value = pickle.load(stream)
    assert set(value) == set(MARKS)
    return value


def signature(cell: str, mark: str, fold: int) -> dict:
    directory = split(cell, fold)
    full = full_fold(cell, fold)
    value = dict(protocol=PROTOCOL, method="masking/" + mark, celltype=cell,
                 fold=fold, mask_rule=CONFIG["mask_rule"],
                 marks=list(MARKS), seed=42 + fold - 1,
                 config_sha256=sha(CONFIG_PATH),
                 ablation_code_digest=source_digest(HERE, {".py"}),
                 launcher_code_digest=source_digest(LAUNCHER, {".py", ".sh", ".json"}),
                 v4_common_sha256=sha(V4_CODE / "common.py"),
                 v4_model_sha256=sha(V4_CODE / "models/eat_cross_attention.py"),
                 model_config_sha256=sha(MODEL_CONFIG),
                 dataset_sha256=sha(dataset(cell)),
                 feature_schema_sha256=sha(SCHEMA),
                 cohort_sha256=sha(cohort(cell)),
                 split_sha256={name: sha(directory / f"{name}_gene_ids.tsv")
                               for name in ("train", "validation", "test")},
                 scaler_sha256=sha(directory / "scaler.pkl"),
                 full_checkpoint_sha256=sha(full / "best_model.pt"),
                 full_test_receipt_sha256=sha(full / "test_evaluation_receipt.json"))
    existing = mask_fold(cell, mark, fold) / "signature.json"
    if existing.exists():
        observed = json.loads(existing.read_text())
        keys = ("ablation_code_digest", "launcher_code_digest")
        if any(observed[key] != value[key] for key in keys):
            assert cell == CONFIG["pilot_cell"], "Unexpected historical source version"
            snapshot = ROOT / "operations/top30_ablation/source_snapshot_pilot"
            assert source_digest(snapshot / "ablation", {".py"}) == observed[keys[0]]
            assert source_digest(snapshot / "launcher",
                                 {".py", ".sh", ".json"}) == observed[keys[1]]
            for key in keys:
                value[key] = observed[key]
    return value


def write_json(path: Path, value: dict) -> None:
    content = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if path.exists():
        assert path.read_text() == content, f"Frozen file differs: {path}"
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temp.write_text(content)
    temp.replace(path)


def write_tsv(path: Path, frame: pd.DataFrame) -> None:
    assert not path.exists(), f"Frozen file already exists: {path}"
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    frame.to_csv(temp, sep="\t", index=False, compression="gzip"
                 if path.suffix == ".gz" else None)
    temp.replace(path)


def predictions(cell: str, fold: int, name: str,
                genes: list[str], probabilities: np.ndarray) -> pd.DataFrame:
    expected = role(cell, fold, name)
    assert genes == expected.gene_id.tolist()
    assert probabilities.shape == (len(expected), 3)
    assert np.isfinite(probabilities).all()
    assert np.allclose(probabilities.sum(axis=1), 1, atol=1e-5)
    frame = pd.DataFrame({"gene_id": genes,
                          "true_label": expected.label.to_numpy(),
                          "pred_label": probabilities.argmax(axis=1),
                          "fold": fold})
    for index, column in enumerate(PROBS):
        frame[column] = probabilities[:, index]
    return frame


def metrics_from_predictions(frame: pd.DataFrame) -> dict:
    return v4().core.evaluate_predictions(
        frame.true_label.to_numpy(), frame.pred_label.to_numpy(),
        frame[list(PROBS)].to_numpy())


def verify_full_cell(cell: str, check_dataset: bool = False) -> dict:
    check_static()
    root = cell_root(cell)
    assert root.is_dir() and (root / "masking").is_dir()
    assert dataset(cell).is_file() and v4_entry(cell).is_dir()
    source_cohort = v4_entry(cell).resolve().parents[1] / "cohorts" / cell / "cohort.tsv"
    assert sha(cohort(cell)) == sha(source_cohort)
    table = pd.read_csv(cohort(cell), sep="\t")
    assert table.gene_id.is_unique and set(table.label) == {0, 1, 2}
    assert set(table.fold) == {1, 2, 3, 4, 5}
    obj = load_dataset(cell) if check_dataset else None
    all_test = []
    for fold in range(1, 6):
        groups = {name: role(cell, fold, name)
                  for name in ("train", "validation", "test")}
        ids = {name: set(group.gene_id) for name, group in groups.items()}
        assert all(ids[a].isdisjoint(ids[b])
                   for a in ids for b in ids if a < b)
        assert set.union(*ids.values()) == set(table.gene_id)
        assert ids["test"] == set(table.loc[table.fold == fold, "gene_id"])
        for name, group in groups.items():
            source = table.set_index("gene_id").loc[group.gene_id]
            assert source.dataset_index.tolist() == group.dataset_index.tolist()
            assert source.label.tolist() == group.label.tolist()
            if obj is not None:
                indices = group.dataset_index.astype(int).tolist()
                assert [obj["gene_ids"][i] for i in indices] == group.gene_id.tolist()
                assert obj["labels"][indices].tolist() == group.label.tolist()
        directory = split(cell, fold)
        cfg = json.loads((directory / "split_config.json").read_text())
        assert cfg["scaler_fit_gene_ids_sha256"] == sha(directory / "train_gene_ids.tsv")
        assert cfg["scaler_sha256"] == sha(directory / "scaler.pkl")
        assert cfg["role_sizes"] == {name: len(group) for name, group in groups.items()}
        full = full_fold(cell, fold)
        full_sig = json.loads((full / "signature.json").read_text())
        assert full_sig["cohort_sha256"] == sha(cohort(cell))
        assert full_sig["scaler_sha256"] == sha(directory / "scaler.pkl")
        assert full_sig["split_sha256"] == {
            name: sha(directory / f"{name}_gene_ids.tsv") for name in groups}
        best = sha(full / "best_model.pt")
        val = json.loads((full / "validation_metrics.json").read_text())
        assert val["checkpoint_sha256"] == best
        weights = v4().core.compute_class_weights(
            np.asarray(groups["train"].label, dtype=int)).tolist()
        assert np.allclose(weights, val["class_weights"], atol=1e-7)
        receipt = json.loads((full / "test_evaluation_receipt.json").read_text())
        assert receipt["checkpoint_sha256"] == best
        assert receipt["predictions_sha256"] == sha(full / "test_predictions.tsv.gz")
        assert receipt["metrics_sha256"] == sha(full / "test_metrics.json")
        pred = pd.read_csv(full / "test_predictions.tsv.gz", sep="\t")
        assert pred.gene_id.tolist() == groups["test"].gene_id.tolist()
        assert pred.true_label.tolist() == groups["test"].label.tolist()
        all_test.extend(pred.gene_id.tolist())
    assert len(all_test) == len(table) == len(set(all_test))
    return dict(status="passed", celltype=cell, genes=len(table), folds=5,
                full_checkpoints=5, full_test_receipts=5,
                dataset_verified=bool(check_dataset))
