"""Pinned Top30 masking routes, per-cell subprocess environment and checks."""
import hashlib
import json
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONFIG_PATH = HERE / "configs/top30_ablation.json"
CONFIG = json.loads(CONFIG_PATH.read_text())
ROOT = Path(CONFIG["result_root"])
ABLATION = HERE.parents[1] / "EpiAging_AT_v5" / "ablation"
PYTHON = Path("/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/bin/python")
CELLS = tuple(json.loads(Path(CONFIG["celltypes_source"]).read_text())["celltypes"])
OPERATIONS = ROOT / "operations/top30_ablation"


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def validate_static():
    assert len(CELLS) == len(set(CELLS)) == 30
    assert CONFIG["pilot_cell"] in CELLS
    assert CONFIG["max_parallel_cells"] == 4
    assert CONFIG["scope"] == "top30_masking_only"
    assert tuple(CONFIG["marks"]) == ("H3K27ac", "H3K4me3", "H3K4me1",
                                      "H3K36me3", "H3K27me3", "H3K9me3")
    assert sha(CONFIG["celltypes_source"]) == CONFIG["celltypes_source_sha256"]
    assert sha(CONFIG["model_config"]) == CONFIG["model_config_sha256"]
    assert sha(CONFIG["feature_schema"]) == CONFIG["feature_schema_sha256"]
    assert ROOT.is_dir() and ABLATION.is_dir() and PYTHON.is_file()
    for cell in CELLS:
        assert (ROOT / "run_records/top30" / cell).is_dir()
        assert (ROOT / "run_records/top30" / cell / "masking").is_dir()
        assert (Path(CONFIG["dataset_root"]) / cell / "dataset.pt").is_file()
    return True


def cell_env():
    env = os.environ.copy()
    env.update(OMP_NUM_THREADS="8", MKL_NUM_THREADS="8", OPENBLAS_NUM_THREADS="8",
               PYTHONUNBUFFERED="1",
               LD_LIBRARY_PATH="/storage/zhangyanxiaoLab/suzhuojie/miniconda3/envs/pytorch_env/lib")
    return env
