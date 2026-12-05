"""Read-only prelaunch checks for all V5 Full Top30 route and approval boundaries."""
import json
import os
import sys
from pathlib import Path

LAUNCHER = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(LAUNCHER))
import runtime as rt


def main():
    rt.validate_static()
    seen = set()
    for cell in rt.CELLS:
        assert cell not in seen
        seen.add(cell)
        entry = rt.PROJECT / "output/EpiAging_AT_v4/Top30_results/celltypes" / cell
        source = entry.resolve().parents[1] / "cohorts" / cell / "cohort.tsv"
        assert source.is_file(), (cell, source)
        root = rt.cell_root(cell)
        assert root.is_relative_to(rt.RESULT)
        assert root.name == cell
    for stage in ("preflight", "pilot_train", "batch_train", "aggregate"):
        approval = rt.RESULT / "operations" / "approvals" / f"{stage}.json"
        if approval.exists():
            receipt = json.loads(approval.read_text())
            assert receipt["status"] == "approved"
            assert receipt["stage"] == stage
            assert receipt["config_sha256"] == rt.sha(rt.CONFIG_PATH)
            assert receipt["max_parallel"] >= 1
    assert (rt.CORE / "train_full.py").is_file()
    assert (rt.CORE / "evaluate_test_once.py").is_file()
    assert (rt.HERE / "launch_top30_full.sh").is_file()
    print(json.dumps(dict(status="passed", cells=len(seen),
                          approved_stages=[stage for stage in
                              ("preflight", "pilot_train", "batch_train", "aggregate")
                              if (rt.RESULT / "operations" / "approvals" /
                                  f"{stage}.json").exists()])))


if __name__ == "__main__":
    main()
