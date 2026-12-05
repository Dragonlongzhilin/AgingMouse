"""Reusable V5 baseline I/O. All sample and result paths come from a launcher."""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import pickle
import sys
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import torch

PROTOCOL = "nested_outer_test_inner_validation_v5"
MARKS = ("H3K27ac", "H3K4me3", "H3K4me1", "H3K36me3", "H3K27me3", "H3K9me3")
METHODS = ("rf_full",) + tuple(f"single/{mark}" for mark in MARKS)
PROBS = ("prob_unchanged", "prob_up", "prob_down")
HERE = Path(__file__).resolve().parent


def sha(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def source_hashes(directory: Path) -> dict[str, str]:
    return {str(p.relative_to(directory)): sha(p) for p in sorted(directory.rglob("*"))
            if p.is_file() and p.suffix in {".py", ".json", ".yaml", ".sh", ".md"}}


def write_json(path: Path, value: dict, frozen: bool = True) -> None:
    path = Path(path)
    content = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if path.exists():
        if frozen:
            assert path.read_text() == content, f"Frozen file changed: {path}"
            return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(content)
    tmp.replace(path)


def write_tsv(path: Path, frame: pd.DataFrame, frozen: bool = True) -> None:
    path = Path(path)
    if path.exists() and frozen:
        old = pd.read_csv(path, sep="\t")
        pd.testing.assert_frame_equal(old, frame.reset_index(drop=True), check_dtype=False)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    frame.to_csv(tmp, sep="\t", index=False,
                 compression="gzip" if path.suffix == ".gz" else None)
    tmp.replace(path)


@dataclass(frozen=True)
class Context:
    cell: str
    dataset: Path
    root: Path
    v4_entry: Path
    v4_code: Path
    model_config: Path
    schema: Path
    launcher_config: Path

    @property
    def full(self) -> Path:
        return self.root / "full"

    @property
    def v4_full(self) -> Path:
        return self.v4_entry / "full"

    @property
    def cohort(self) -> Path:
        return self.root / "cohort" / "cohort.tsv"

    def split(self, fold: int) -> Path:
        assert 1 <= fold <= 5
        return self.root / "splits" / f"fold_{fold:02d}"

    def method_root(self, method: str) -> Path:
        assert method in METHODS
        return self.root / method

    def fold_root(self, method: str, fold: int) -> Path:
        return self.method_root(method) / f"fold_{fold:02d}"

    def role(self, fold: int, role: str) -> pd.DataFrame:
        assert role in {"train", "validation", "test"}
        frame = pd.read_csv(self.split(fold) / f"{role}_gene_ids.tsv", sep="\t")
        assert frame.role.eq(role).all() and frame.outer_fold.eq(fold).all()
        assert frame.gene_id.is_unique
        return frame

    @property
    def v4_cohort(self) -> Path:
        return self.v4_entry.resolve().parents[1] / "cohorts" / self.cell / "cohort.tsv"


def context() -> Context:
    names = ("CELL", "DATASET", "RUN_ROOT", "V4_ENTRY", "V4_CODE",
             "MODEL_CONFIG", "SCHEMA", "LAUNCHER_CONFIG")
    values = {name: os.environ[f"EAT_BASELINE_{name}"] for name in names}
    ctx = Context(values["CELL"], Path(values["DATASET"]), Path(values["RUN_ROOT"]),
                  Path(values["V4_ENTRY"]), Path(values["V4_CODE"]),
                  Path(values["MODEL_CONFIG"]), Path(values["SCHEMA"]),
                  Path(values["LAUNCHER_CONFIG"]))
    assert ctx.cell and "/" not in ctx.cell
    assert ctx.root.name == ctx.cell
    for path in (ctx.dataset, ctx.cohort, ctx.v4_cohort,
                 ctx.model_config, ctx.schema, ctx.launcher_config):
        assert path.is_file(), path
    assert ctx.full.is_dir() and ctx.v4_full.is_dir()
    return ctx


@lru_cache(maxsize=2)
def v4_common(code: str):
    code_path = Path(code)
    sys.path.insert(1, str(code_path))
    spec = importlib.util.spec_from_file_location("_baseline_v4_common", code_path / "common.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def setup(ctx: Context) -> None:
    model = json.loads(ctx.model_config.read_text())
    assert tuple(model["marks"]) == MARKS and model["device"] == "cpu"
    torch.set_num_threads(model["num_threads"])
    torch.set_num_interop_threads(1)


@lru_cache(maxsize=4)
def load_dataset(path: str, code: str, schema: str):
    """Apply the exact V4 per-bin log1p transformation to an explicit dataset."""
    v4 = v4_common(code)
    raw = torch.load(path, map_location="cpu", weights_only=True)
    assert raw["feature_schema_sha256"] == sha(Path(schema))
    assert tuple(raw["marks"]) == MARKS
    assert raw["feature_names"] == ["m3", "m27", "dist_to_tss_kb",
                                    "rel_gene_start", "overlap_gene"]
    assert len(set(raw["gene_ids"])) == len(raw["gene_ids"])
    obj = dict(raw)
    obj["modalities"] = {}
    for mark in MARKS:
        m = dict(raw["modalities"][mark])
        x = m["tokens"].numpy()
        valid = m["valid_mask"].numpy()
        assert np.isfinite(x[valid]).all() and (x[valid, :2] >= 0).all()
        assert np.all(np.diff(m["offsets"].numpy()) <= 256)
        out = np.zeros_like(x)
        out[valid, :2] = np.log1p(x[valid, :2].astype(np.float64))
        out[valid, 2:] = x[valid, 2:]
        m["tokens"] = torch.from_numpy(out)
        obj["modalities"][mark] = m
    obj["feature_names"] = ["log1p_m3", "log1p_m27"] + raw["feature_names"][2:]
    assert obj["feature_names"] == ["log1p_m3", "log1p_m27",
                                    "dist_to_tss_kb", "rel_gene_start", "overlap_gene"]
    assert v4.MARKS == list(MARKS)
    return obj


def indices(ctx: Context, fold: int, role: str) -> list[int]:
    return ctx.role(fold, role).dataset_index.astype(int).tolist()


def method_marks(method: str) -> list[str]:
    assert method in METHODS
    return list(MARKS) if method == "rf_full" else [method.split("/", 1)[1]]


def signature(ctx: Context, method: str, fold: int) -> dict:
    assert method in METHODS
    split = ctx.split(fold)
    return dict(protocol=PROTOCOL, celltype=ctx.cell, method=method, fold=fold,
                cohort_sha256=sha(ctx.cohort), dataset_sha256=sha(ctx.dataset),
                model_config_sha256=sha(ctx.model_config),
                feature_schema_sha256=sha(ctx.schema),
                launcher_config_sha256=sha(ctx.launcher_config),
                baseline_code_sha256=hashlib.sha256(
                    json.dumps(source_hashes(HERE), sort_keys=True).encode()).hexdigest(),
                launcher_code_sha256=hashlib.sha256(
                    json.dumps(source_hashes(ctx.launcher_config.parent.parent),
                               sort_keys=True).encode()).hexdigest(),
                v4_common_sha256=sha(ctx.v4_code / "common.py"),
                v4_rf_source_sha256=sha(ctx.v4_code / "vendor/dataset_io.py"),
                v4_model_sha256=sha(ctx.v4_code / "models/eat_cross_attention.py"),
                split_sha256={role: sha(split / f"{role}_gene_ids.tsv")
                              for role in ("train", "validation", "test")},
                scaler_sha256=sha(split / "scaler.pkl"),
                full_receipt_sha256=sha(ctx.full / f"fold_{fold:02d}" /
                                        "test_evaluation_receipt.json"),
                marks=method_marks(method),
                seed=42 + fold - 1)


def require_signature(ctx: Context, method: str, fold: int) -> dict:
    expected = signature(ctx, method, fold)
    observed = json.loads((ctx.fold_root(method, fold) / "signature.json").read_text())
    assert observed == expected, (ctx.cell, method, fold, "signature mismatch")
    return observed


def metrics_from_predictions(frame: pd.DataFrame, code: str) -> dict:
    v4 = v4_common(code)
    return v4.core.evaluate_predictions(
        frame.true_label.to_numpy(), frame.pred_label.to_numpy(),
        frame[list(PROBS)].to_numpy())


def predictions(ctx: Context, fold: int, genes: list[str],
                probabilities: np.ndarray, role: str) -> pd.DataFrame:
    expected = ctx.role(fold, role)
    assert genes == expected.gene_id.tolist()
    assert probabilities.shape == (len(expected), 3)
    assert np.isfinite(probabilities).all()
    assert np.allclose(probabilities.sum(axis=1), 1, atol=1e-5)
    frame = pd.DataFrame(dict(gene_id=genes, true_label=expected.label,
                              pred_label=probabilities.argmax(axis=1),
                              fold=fold))
    for i, name in enumerate(PROBS):
        frame[name] = probabilities[:, i]
    return frame


def scalers(ctx: Context, fold: int, marks: list[str]) -> dict:
    with (ctx.split(fold) / "scaler.pkl").open("rb") as stream:
        all_scalers = pickle.load(stream)
    assert set(all_scalers) == set(MARKS)
    return {mark: all_scalers[mark] for mark in marks}
