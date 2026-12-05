"""Bounded V5 Full coordinator with explicit stage stops and no auto restart."""
import argparse
import fcntl
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime, timezone

import runtime as rt


def now():
    return datetime.now(timezone.utc).isoformat()


def resource_snapshot():
    mem = {}
    with open("/proc/meminfo") as stream:
        for line in stream:
            key, value = line.split(":", 1)
            if key in {"MemAvailable", "SwapFree", "SwapTotal"}:
                mem[key] = int(value.split()[0]) / 1024**2
    disk = shutil.disk_usage(rt.RESULT.parent)
    return dict(at=now(), logical_cpus=os.cpu_count(),
                load_average=os.getloadavg(),
                available_memory_gib=mem.get("MemAvailable"),
                swap_free_gib=mem.get("SwapFree"),
                swap_total_gib=mem.get("SwapTotal"),
                result_filesystem_free_gib=disk.free / 1024**3)


def save_state(state):
    paths = (rt.RESULT / "operations" / "coordinator.json",
             rt.RESULT / "operations" / "runs" / f"{state['run_id']}.json")
    content = json.dumps(state, indent=2, sort_keys=True) + "\n"
    for path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(content)
        tmp.replace(path)


def run_cell(cell, phase, approval_stage):
    log_dir = rt.RESULT / "logs" / cell
    log_dir.mkdir(parents=True, exist_ok=True)
    log = log_dir / f"{phase}_{now().replace(':', '')}.log"
    command = [str(rt.PYTHON), "-B", str(rt.HERE / "run_cell.py"),
               "--cell", cell, "--phase", phase]
    if approval_stage:
        command += ["--approval-stage", approval_stage]
    with log.open("x") as stream:
        result = subprocess.run(command, cwd=rt.HERE, stdout=stream,
                                stderr=subprocess.STDOUT, env=rt.cell_env(cell))
    return dict(celltype=cell, returncode=result.returncode, log=str(log))


def dispatch(cells, phase, approval_stage, parallel):
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    state = dict(run_id=run_id, stage=approval_stage or phase,
                 status="running", started_at=now(),
                 pending=list(cells), active=[], completed=[], failed=[],
                 resource_before=resource_snapshot())
    save_state(state)
    pending = iter(cells)
    active = {}
    failed = False
    with ThreadPoolExecutor(max_workers=parallel) as pool:
        while len(active) < parallel:
            try:
                cell = next(pending)
            except StopIteration:
                break
            active[pool.submit(run_cell, cell, phase, approval_stage)] = cell
            state["pending"].remove(cell)
            state["active"].append(cell)
        save_state(state)
        while active:
            done, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in done:
                cell = active.pop(future)
                state["active"].remove(cell)
                try:
                    outcome = future.result()
                except Exception as error:
                    outcome = dict(celltype=cell, returncode=-1, error=repr(error))
                if outcome["returncode"] == 0:
                    state["completed"].append(outcome)
                else:
                    state["failed"].append(outcome)
                    failed = True
            if not failed:
                while len(active) < parallel:
                    try:
                        cell = next(pending)
                    except StopIteration:
                        break
                    active[pool.submit(run_cell, cell, phase, approval_stage)] = cell
                    state["pending"].remove(cell)
                    state["active"].append(cell)
            state["updated_at"] = now()
            save_state(state)
    state["status"] = "failed_waiting_review" if failed else "completed_waiting_review"
    state["finished_at"] = now()
    state["resource_after"] = resource_snapshot()
    save_state(state)
    if failed:
        raise RuntimeError(f"One or more V5 Full cells failed; review {rt.RESULT}/operations/coordinator.json")
    return state


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase",
                        choices=("audit", "preflight", "pilot", "batch", "aggregate"),
                        default="audit")
    parser.add_argument("--cells", nargs="*", choices=rt.CELLS)
    parser.add_argument("--max-parallel", type=int, default=1)
    args = parser.parse_args()
    rt.validate_static()
    cells = args.cells or []
    if args.phase == "audit":
        command = [str(rt.PYTHON), "-B", str(rt.CORE / "audit_inputs.py")]
        if cells:
            assert len(cells) == 1, "Audit accepts one cell or all cells"
            command += ["--cell", cells[0]]
        subprocess.run(command, check=True)
        return
    if args.phase == "aggregate":
        assert not cells and args.max_parallel == 1
        rt.require_approval("aggregate", rt.CELLS)
        subprocess.run([str(rt.PYTHON), "-B",
                        str(rt.CORE / "summarize_top30.py")], check=True)
        return
    assert cells and len(set(cells)) == len(cells), "Explicit unique cells are required"
    if args.phase in {"preflight", "pilot"}:
        assert len(cells) == 1 and args.max_parallel == 1
    stage = {"preflight": "preflight", "pilot": "pilot_train",
             "batch": "batch_train"}[args.phase]
    rt.require_approval(stage, cells, args.max_parallel)
    previous_path = rt.RESULT / "operations" / "coordinator.json"
    if previous_path.exists():
        previous = json.loads(previous_path.read_text())
        assert previous["status"] not in {"running", "failed_waiting_review"}, (
            "Prior coordinator requires review", previous_path)
    phase = "prepare" if args.phase == "preflight" else "execute"
    rt.RESULT.mkdir(parents=True, exist_ok=True)
    lock_path = rt.RESULT / "operations" / "launcher.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        state = dispatch(cells, phase, stage, args.max_parallel)
    print(json.dumps(state, ensure_ascii=False, sort_keys=True))


if __name__ == "__main__":
    main()
