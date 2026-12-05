"""The frozen V4 72-feature Random Forest representation."""
import importlib.util
from functools import lru_cache
from pathlib import Path

import numpy as np

from common import MARKS


@lru_cache(maxsize=2)
def v4_rf_features(code):
    path = Path(code) / "vendor/dataset_io.py"
    spec = importlib.util.spec_from_file_location("_baseline_v4_dataset_io", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module.rf_features


def features(obj, v4_code):
    assert tuple(obj["marks"]) == MARKS
    matrix, names = v4_rf_features(str(v4_code))(obj)
    names = [name.replace("__m3_", "__log1p_m3_")
                 .replace("__m27_", "__log1p_m27_") for name in names]
    assert matrix.shape == (len(obj["gene_ids"]), 72)
    assert len(names) == len(set(names)) == 72
    assert np.isfinite(matrix).all()
    return matrix, names
