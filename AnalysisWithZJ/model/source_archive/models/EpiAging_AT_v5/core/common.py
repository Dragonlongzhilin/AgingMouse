"""Shared V5 Full paths, frozen inputs, and read-only V4 bridge."""
import hashlib
import importlib.util
import json
import os
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch

PROJECT = Path("/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model")
CODE = Path(__file__).resolve().parent
LAUNCHER = PROJECT / "code/models/v5_launchers/top30_full_20260923"
V4_CODE = PROJECT / "code/models/EpiAging_AT_v4"
V4_ROOT = PROJECT / "output/EpiAging_AT_v4/Top30_results"
CONFIG_PATH = LAUNCHER / "configs/top30_full.yaml"
CONFIG = json.loads(CONFIG_PATH.read_text())
MODEL_PATH = V4_CODE / "configs/model_v4.yaml"
MODEL = json.loads(MODEL_PATH.read_text())
TOP30_PATH = V4_CODE / "configs/top30.yaml"
CELLTYPES = json.loads(TOP30_PATH.read_text())["celltypes"]
PROTOCOL = "nested_outer_test_inner_validation_v5"
CELL = os.environ["EAT_V5_CELL"]
ROOT = Path(os.environ["EAT_V5_RUN_ROOT"])
V4_ENTRY = V4_ROOT / "celltypes" / CELL
V4_RUN_ROOT = V4_ENTRY.resolve().parents[1]
V4_COHORT = V4_RUN_ROOT / "cohorts" / CELL / "cohort.tsv"
V4_FULL = V4_ENTRY / "full"

sys.path.insert(0, str(V4_CODE))
spec = importlib.util.spec_from_file_location("_frozen_v4_common", V4_CODE / "common.py")
v4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v4)
core = v4.core


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_json(path, value, frozen=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    content = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
    if frozen and path.exists():
        assert path.read_text() == content, f"Frozen file changed: {path}"
        return
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(content)
    tmp.replace(path)


def write_tsv(path, frame, frozen=False):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if frozen and path.exists():
        old = pd.read_csv(path, sep="\t")
        pd.testing.assert_frame_equal(old, frame.reset_index(drop=True), check_dtype=False)
        return
    tmp = path.with_name(path.name + ".tmp")
    frame.to_csv(tmp, sep="\t", index=False,
                 compression="gzip" if path.suffix == ".gz" else None)
    tmp.replace(path)


def source_paths():
    result = v4.source_paths(CELL)
    result.update(v4_cohort=V4_COHORT, v4_common=V4_CODE / "common.py",
                  v4_model=V4_CODE / "models/eat_cross_attention.py",
                  v4_core=V4_CODE / "vendor/train_eat_5fold_v3.py",
                  v4_model_config=MODEL_PATH, v4_top30_config=TOP30_PATH)
    for fold in range(1, 6):
        result[f"v4_predictions_fold_{fold:02d}"] = (
            V4_FULL / f"fold_{fold:02d}/predictions.tsv.gz")
    return result


def code_paths():
    paths = []
    for root in (CODE, LAUNCHER):
        paths.extend(p for p in root.rglob("*")
                     if p.is_file() and p.suffix in {".py", ".yaml", ".sh", ".md"})
    return sorted(paths)


def setup():
    torch.set_num_threads(MODEL["num_threads"])
    torch.set_num_interop_threads(1)


def validate_config():
    assert CELL in CELLTYPES and len(CELLTYPES) == 30
    assert V4_ENTRY.is_dir() and V4_COHORT.is_file()
    assert CONFIG["protocol"] == PROTOCOL
    assert CONFIG["cohort_policy"] == "v4_fixed_cohort"
    assert CONFIG["inner_validation_fraction"] == 0.2
    assert sha(MODEL_PATH) == CONFIG["v4_model_config_sha256"]
    assert sha(TOP30_PATH) == CONFIG["v4_top30_config_sha256"]
    assert MODEL["device"] == "cpu"
    assert all(CONFIG["decision_status"][name] == "approved"
               for name in ("remote_result_root", "split_seed",
                            "cohort_policy", "pilot_cell"))
    base = Path(CONFIG["result_root"]).resolve()
    assert ROOT.resolve().is_relative_to(base), (ROOT, base)
    assert ROOT.name == CELL
    return True


def initialize():
    validate_config()
    assert not (ROOT / "manifest/execution.json").exists()
    rows = []
    for role, path in source_paths().items():
        assert path.is_file(), f"Missing source: {path}"
        rows.append(dict(role=role, path=str(path), sha256=sha(path)))
    for path in code_paths():
        rows.append(dict(role="v5_code", path=str(path), sha256=sha(path)))
    manifest = dict(host=platform.node(), python=sys.version,
                    torch=torch.__version__, numpy=np.__version__,
                    pandas=pd.__version__, device="cpu",
                    num_threads=MODEL["num_threads"],
                    num_workers=MODEL["num_workers"], celltype=CELL,
                    protocol=PROTOCOL, root=str(ROOT), code=str(CODE),
                    launcher=str(LAUNCHER), source_hashes=rows)
    write_tsv(ROOT / "manifest/source_hashes.tsv", pd.DataFrame(rows), frozen=True)
    write_json(ROOT / "manifest/run_config.json", CONFIG, frozen=True)
    write_json(ROOT / "manifest/execution.json", manifest, frozen=True)
    return manifest


def check_execution():
    validate_config()
    manifest = json.loads((ROOT / "manifest/execution.json").read_text())
    assert manifest["root"] == str(ROOT) and manifest["code"] == str(CODE)
    assert manifest["launcher"] == str(LAUNCHER)
    assert manifest["celltype"] == CELL and manifest["protocol"] == PROTOCOL
    assert manifest["host"] == platform.node()
    assert manifest["torch"] == torch.__version__
    current = {str(path): sha(path) for path in code_paths()}
    expected = {item["path"]: item["sha256"]
                for item in manifest["source_hashes"] if item["role"] == "v5_code"}
    assert current == expected, "V5 source changed after initialization"
    for item in manifest["source_hashes"]:
        if item["role"] != "v5_code":
            assert sha(item["path"]) == item["sha256"], item["path"]
    assert json.loads((ROOT / "manifest/run_config.json").read_text()) == CONFIG
    return manifest


def split_path(fold):
    return ROOT / "splits" / f"fold_{fold:02d}"


def fold_path(fold):
    return ROOT / "full" / f"fold_{fold:02d}"


def read_role(fold, role):
    frame = pd.read_csv(split_path(fold) / f"{role}_gene_ids.tsv", sep="\t")
    assert frame.role.eq(role).all() and frame.outer_fold.eq(fold).all()
    return frame


def read_cohort():
    frame = pd.read_csv(ROOT / "cohort" / "cohort.tsv", sep="\t")
    assert frame.gene_id.is_unique and len(frame) > 0
    assert set(frame.label) == {0, 1, 2}
    assert set(frame.fold) == {1, 2, 3, 4, 5}
    assert sha(ROOT / "cohort" / "cohort.tsv") == sha(V4_COHORT)
    return frame


def signature(fold):
    return dict(protocol=PROTOCOL, fold=fold, celltype=CELL,
                execution_sha256=sha(ROOT / "manifest/execution.json"),
                cohort_sha256=sha(ROOT / "cohort" / "cohort.tsv"),
                split_sha256={role: sha(split_path(fold) / f"{role}_gene_ids.tsv")
                              for role in ("train", "validation", "test")},
                scaler_sha256=sha(split_path(fold) / "scaler.pkl"),
                model_config_sha256=sha(MODEL_PATH))
