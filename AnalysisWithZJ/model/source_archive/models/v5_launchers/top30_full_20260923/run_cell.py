"""Run one V5 Full cell through one explicitly approved stage."""
import argparse
import json
import os
import subprocess
import sys

import runtime as rt


SCRIPTS = {
    "train": "train_full.py",
    "test": "evaluate_test_once.py",
    "summarize": "summarize.py",
    "plot": "plot.py",
    "validate": "validate.py",
}


def run_script(name, env, *arguments):
    command = [str(rt.PYTHON), "-B", str(rt.CORE / name), *arguments]
    subprocess.run(command, env=env, check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell", required=True, choices=rt.CELLS)
    parser.add_argument("--phase", required=True,
                        choices=("audit", "prepare", "train", "test",
                                 "summarize", "plot", "validate", "execute"))
    parser.add_argument("--approval-stage",
                        choices=("preflight", "pilot_train", "batch_train"))
    args = parser.parse_args()
    rt.validate_static()
    cell = args.cell
    env = rt.cell_env(cell)
    if args.phase == "audit":
        run_script("audit_inputs.py", env, "--cell", cell)
        return

    os.environ.update(env)
    sys.path.insert(0, str(rt.CORE))
    import common
    from prepare_splits import validate_splits

    if args.phase == "prepare":
        assert args.approval_stage == "preflight"
        rt.require_approval("preflight", [cell])
        if (common.ROOT / "manifest/execution.json").exists():
            common.check_execution()
        else:
            common.initialize()
        run_script("prepare_splits.py", env)
        run_script("plot_preflight.py", env)
        rt.ensure_cell_entry(cell)
        return

    common.check_execution()
    validate_splits()
    if args.phase == "validate":
        run_script(SCRIPTS["validate"], env)
        return

    assert args.approval_stage in {"pilot_train", "batch_train"}
    rt.require_approval(args.approval_stage, [cell])
    phases = ("train", "test", "summarize", "plot", "validate") if (
        args.phase == "execute") else (args.phase,)
    for phase in phases:
        run_script(SCRIPTS[phase], env)


if __name__ == "__main__":
    main()
