"""Frozen launcher paths, explicit stage approvals, and per-cell environment."""
import hashlib
import json
import os
from pathlib import Path

PROJECT = Path("/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model")
HERE = Path(__file__).resolve().parent
CORE = PROJECT / "code/models/EpiAging_AT_v5/core"
CONFIG_PATH = HERE / "configs/top30_full.yaml"
CONFIG = json.loads(CONFIG_PATH.read_text())
V4_CODE = PROJECT / "code/models/EpiAging_AT_v4"
V4_TOP30 = V4_CODE / "configs/top30.yaml"
V4_MODEL = V4_CODE / "configs/model_v4.yaml"
CELLS = json.loads(V4_TOP30.read_text())["celltypes"]
RESULT = Path(CONFIG["result_root"])
PYTHON = Path("/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/bin/python")


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_static():
    assert len(CELLS) == len(set(CELLS)) == 30
    assert sha(V4_TOP30) == CONFIG["v4_top30_config_sha256"]
    assert sha(V4_MODEL) == CONFIG["v4_model_config_sha256"]
    assert CONFIG["protocol"] == "nested_outer_test_inner_validation_v5"
    assert CONFIG["cohort_policy"] == "v4_fixed_cohort"
    assert CONFIG["inner_validation_fraction"] == 0.2
    assert PYTHON.is_file()
    return True


def require_approval(stage, cells, max_parallel=1):
    validate_static()
    required = ("remote_result_root", "split_seed", "cohort_policy", "pilot_cell")
    if stage in {"batch_train", "aggregate"}:
        required += ("reuse_colon_pilot",)
    assert all(CONFIG["decision_status"][name] == "approved" for name in required), (
        "Scientific and output decisions are still pending", required)
    path = RESULT / "operations" / "approvals" / f"{stage}.json"
    assert path.is_file(), f"Stage approval is missing: {path}"
    receipt = json.loads(path.read_text())
    assert receipt["status"] == "approved" and receipt["stage"] == stage
    assert receipt["config_sha256"] == sha(CONFIG_PATH)
    assert set(cells) <= set(receipt["cells"])
    assert max_parallel >= 1 and max_parallel <= receipt["max_parallel"]
    assert receipt.get("approved_at") and receipt.get("scope")
    return receipt


def cell_root(cell):
    assert cell in CELLS
    return RESULT / "run_records" / "top30" / cell


def cell_env(cell):
    env = os.environ.copy()
    env["EAT_V5_CELL"] = cell
    env["EAT_V5_RUN_ROOT"] = str(cell_root(cell))
    env["OMP_NUM_THREADS"] = "8"
    env["MKL_NUM_THREADS"] = "8"
    env["OPENBLAS_NUM_THREADS"] = "8"
    env["PYTHONUNBUFFERED"] = "1"
    env["LD_LIBRARY_PATH"] = (
        "/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/lib")
    return env



def ensure_cell_entry(cell):
    """Expose a cell's canonical result root through the Top30 index."""
    target = cell_root(cell)
    target.mkdir(parents=True, exist_ok=True)
    entry = RESULT / "celltypes" / cell
    entry.parent.mkdir(parents=True, exist_ok=True)
    if entry.is_symlink():
        assert entry.resolve() == target.resolve(), entry
    else:
        assert not entry.exists(), f"Unexpected existing cell entry: {entry}"
        entry.symlink_to(os.path.relpath(target, entry.parent))
    return entry
