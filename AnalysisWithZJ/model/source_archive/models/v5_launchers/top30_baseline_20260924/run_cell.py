"""One cell worker: RF then six single methods, with no overlap inside the cell."""
import argparse
import fcntl
import json
import subprocess
from datetime import datetime, timezone

import runtime as rt


def now():
    return datetime.now(timezone.utc).isoformat()


def call(script, env, *args, capture=False):
    command = [str(rt.PYTHON), "-B", str(rt.BASELINE / script), *args]
    try:
        return subprocess.run(command, cwd=rt.BASELINE, env=env, check=True,
                              text=True, capture_output=capture)
    except subprocess.CalledProcessError as error:
        detail = error.stderr[-8000:] if capture and error.stderr else ""
        raise RuntimeError(f"{script} exited {error.returncode}\n{detail}") from error


def run(cell, phase, stage):
    rt.require_approval(stage, [cell], 1)
    assert phase in {"preflight", "execute"}
    assert stage == ("preflight" if phase == "preflight" else stage)
    env = rt.cell_env(cell)
    lock_path = rt.RESULT / "operations" / f"baseline_{cell}.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if phase == "preflight":
            path = rt.RESULT / "validation" / f"baseline_preflight_{cell}.json"
            if path.exists():
                recorded = json.loads(path.read_text())
                assert recorded["status"] == "passed"
                assert recorded["celltype"] == cell and recorded["folds"] == 5
                assert recorded["dataset_verified"] is True
            else:
                completed = call("validate_splits.py", env, "--check-dataset",
                                 capture=True)
                result = json.loads(completed.stdout)
                path.parent.mkdir(parents=True, exist_ok=True)
                with path.open("x") as stream:
                    stream.write(json.dumps(dict(**result, completed_at=now()),
                                            indent=2, sort_keys=True) + "\n")
                recorded = result
            checked = call("validate_rf_features.py", env, capture=True)
            feature_result = json.loads(checked.stdout)
            assert feature_result["status"] == "passed"
            assert feature_result["celltype"] == cell
            assert feature_result["genes"] == recorded["genes"]
            assert feature_result["feature_count"] == 72
            feature_path = rt.RESULT / "validation" / f"baseline_rf_features_{cell}.json"
            if feature_path.exists():
                previous = json.loads(feature_path.read_text())
                assert {k: v for k, v in previous.items() if k != "completed_at"} == feature_result
            else:
                with feature_path.open("x") as stream:
                    stream.write(json.dumps(dict(**feature_result, completed_at=now()),
                                            indent=2, sort_keys=True) + "\n")
            return dict(celltype=cell, phase=phase, validation=str(path),
                        rf_features_validation=str(feature_path))
        assert stage in {"pilot", "batch"}
        preflight = rt.RESULT / "validation" / f"baseline_preflight_{cell}.json"
        assert preflight.is_file(), f"Missing approved split preflight: {preflight}"
        primary = json.loads(preflight.read_text())
        assert primary["status"] == "passed" and primary["celltype"] == cell
        feature_path = rt.RESULT / "validation" / f"baseline_rf_features_{cell}.json"
        assert feature_path.is_file(), f"Missing RF feature preflight: {feature_path}"
        feature_receipt = json.loads(feature_path.read_text())
        assert feature_receipt["status"] == "passed"
        assert feature_receipt["celltype"] == cell
        assert feature_receipt["genes"] == primary["genes"]
        assert feature_receipt["feature_count"] == 72
        assert feature_receipt["dataset_sha256"] == rt.sha(rt.dataset(cell))
        assert feature_receipt["schema_sha256"] == rt.sha(rt.SCHEMA)
        assert feature_receipt["v4_rf_source_sha256"] == rt.sha(rt.V4_CODE / "vendor/dataset_io.py")
        for method in rt.METHODS:
            finished = rt.cell_root(cell) / method / "summary" / "validation.json"
            comparison = rt.cell_root(cell) / "comparison" / method.replace("/", "_") / "validation.json"
            if finished.exists() and comparison.exists():
                call("validate.py", env, "--method", method)
                if not list((rt.cell_root(cell) / method / "summary" / "figures").glob("*.png")):
                    call("plot.py", env, "--method", method)
                continue
            if method == "rf_full":
                call("train_rf.py", env)
            else:
                call("train_single.py", env, "--mark", method.split("/", 1)[1])
            call("evaluate_test_once.py", env, "--method", method)
            call("summarize.py", env, "--method", method)
            call("compare.py", env, "--method", method)
            call("plot.py", env, "--method", method)
            call("validate.py", env, "--method", method)
        call("validate.py", env, "--write-receipt")
        return dict(celltype=cell, phase=phase, state="completed",
                    validation=str(rt.cell_root(cell) / "summary" /
                                   "baseline_validation.json"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell", required=True, choices=rt.CELLS)
    parser.add_argument("--phase", required=True, choices=("preflight", "execute"))
    parser.add_argument("--approval-stage", required=True,
                        choices=("preflight", "pilot", "batch"))
    args = parser.parse_args()
    assert (args.phase == "preflight") == (args.approval_stage == "preflight")
    result = run(args.cell, args.phase, args.approval_stage)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
