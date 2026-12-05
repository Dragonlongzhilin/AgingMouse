"""Run one Top30 cell's read-only preflight or complete masking suite."""
import argparse
import json
import subprocess
import sys

import runtime as rt

sys.path.insert(0, str(rt.ABLATION))
from common import verify_full_cell


def stage(script, cell, extra=()):
    command = [str(rt.PYTHON), "-B", str(rt.ABLATION / script),
               "--cell", cell, *extra]
    result = subprocess.run(command, cwd=rt.ABLATION, env=rt.cell_env(),
                            check=True)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cell", required=True, choices=rt.CELLS)
    parser.add_argument("--phase", required=True, choices=("preflight", "execute"))
    args = parser.parse_args()
    rt.validate_static()
    if args.phase == "preflight":
        result = verify_full_cell(args.cell, check_dataset=False)
        print(json.dumps(result, sort_keys=True), flush=True)
        return
    stage("evaluate_masking.py", args.cell)
    stage("evaluate_test_once.py", args.cell)
    stage("validate_cell.py", args.cell, ("--write-receipt",))
    print(json.dumps(dict(status="passed", celltype=args.cell,
                          test_conditions=30), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
