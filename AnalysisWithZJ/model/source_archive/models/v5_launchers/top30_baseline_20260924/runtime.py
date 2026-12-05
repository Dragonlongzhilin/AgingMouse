"""Top30-only routing, immutable source checks, and explicit stage approvals."""
import hashlib
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASELINE = HERE.parents[1] / "EpiAging_AT_v5" / "baseline"
CONFIG_PATH = HERE / "configs" / "top30_baseline.json"
CONFIG = json.loads(CONFIG_PATH.read_text())
RESULT = Path(CONFIG["result_root"])
V4_RESULT = Path(CONFIG["v4_result_root"])
V4_CODE = Path(CONFIG["v4_code"])
MODEL_CONFIG = Path(CONFIG["model_config"])
SCHEMA = Path(CONFIG["feature_schema"])
CELL_SOURCE = Path(CONFIG["celltypes_source"])
DATASET_ROOT = Path(CONFIG["dataset_root"])
PYTHON = Path("/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/bin/python")
CELLS = tuple(json.loads(CELL_SOURCE.read_text())["celltypes"])
METHODS = ("rf_full", "single/H3K27ac", "single/H3K4me3", "single/H3K4me1",
           "single/H3K36me3", "single/H3K27me3", "single/H3K9me3")


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_static():
    assert len(CELLS) == len(set(CELLS)) == 30
    assert CONFIG["protocol"] == "nested_outer_test_inner_validation_v5"
    assert CONFIG["max_parallel_cells"] == 10
    assert tuple(CONFIG["method_order"]) == METHODS
    assert sha(CELL_SOURCE) == CONFIG["celltypes_source_sha256"]
    assert sha(MODEL_CONFIG) == CONFIG["model_config_sha256"]
    assert sha(SCHEMA) == CONFIG["feature_schema_sha256"]
    assert BASELINE.is_dir() and PYTHON.is_file()
    assert RESULT.is_dir() and V4_RESULT.is_dir()
    for cell in CELLS:
        assert cell_root(cell).is_dir()
        assert dataset(cell).is_file()
        assert v4_entry(cell).is_dir()
    return True


def cell_root(cell):
    assert cell in CELLS
    return RESULT / "run_records" / "top30" / cell


def dataset(cell):
    assert cell in CELLS
    return DATASET_ROOT / cell / "dataset.pt"


def v4_entry(cell):
    assert cell in CELLS
    return V4_RESULT / "celltypes" / cell


def cell_env(cell):
    root = cell_root(cell)
    env = os.environ.copy()
    entries = dict(CELL=cell, DATASET=dataset(cell), RUN_ROOT=root,
                   V4_ENTRY=v4_entry(cell), V4_CODE=V4_CODE,
                   MODEL_CONFIG=MODEL_CONFIG, SCHEMA=SCHEMA,
                   LAUNCHER_CONFIG=CONFIG_PATH)
    for name, value in entries.items():
        env[f"EAT_BASELINE_{name}"] = str(value)
    env.update(OMP_NUM_THREADS="8", MKL_NUM_THREADS="8", OPENBLAS_NUM_THREADS="8",
               PYTHONUNBUFFERED="1",
               LD_LIBRARY_PATH="/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/lib")
    return env


def approval_path(stage):
    assert stage in {"preflight", "pilot", "batch", "aggregate"}
    return RESULT / "operations" / "approvals" / f"baseline_{stage}.json"


def require_approval(stage, cells, parallel):
    validate_static()
    assert cells and set(cells) <= set(CELLS)
    assert 1 <= parallel <= CONFIG["max_parallel_cells"]
    path = approval_path(stage)
    assert path.is_file(), f"Missing stage approval: {path}"
    receipt = json.loads(path.read_text())
    assert receipt["status"] == "approved" and receipt["stage"] == stage
    assert receipt["config_sha256"] == sha(CONFIG_PATH)
    assert set(cells) <= set(receipt["cells"])
    assert parallel <= receipt["max_parallel_cells"]
    assert receipt.get("approved_at") and receipt.get("scope")
    if stage == "pilot":
        assert len(cells) == parallel == 1
        assert CONFIG["pilot_cell"] == cells[0], "Pilot cell is not frozen in config"
    return receipt
