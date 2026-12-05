"""Approved stage coordinator; one serial worker per cell, at most ten rolling cells."""
import argparse
import fcntl
import json
import os
import shutil
import subprocess
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime, timezone

import runtime as rt


def now():
    return datetime.now(timezone.utc).isoformat()


def resources():
    memory = {}
    with open("/proc/meminfo") as stream:
        for line in stream:
            key, value = line.split(":", 1)
            if key in {"MemAvailable", "SwapFree", "SwapTotal"}:
                memory[key] = int(value.split()[0]) / 1024**2
    swap = {}
    with open("/proc/vmstat") as stream:
        for line in stream:
            fields = line.split()
            if fields[0] in {"pswpin", "pswpout"}:
                swap[fields[0]] = int(fields[1])
    disk = shutil.disk_usage(rt.RESULT)
    return dict(at=now(), cpu_count=os.cpu_count(), load=os.getloadavg(),
                available_memory_gib=memory["MemAvailable"],
                swap_free_gib=memory["SwapFree"],
                swap_total_gib=memory["SwapTotal"],
                swap_in=swap["pswpin"], swap_out=swap["pswpout"],
                disk_free_gib=disk.free / 1024**3)


def may_fill(previous, current):
    assert current["cpu_count"] >= 1
    return (current["available_memory_gib"] >= 128
            and current["disk_free_gib"] >= 200
            and current["load"][0] <= 0.85 * current["cpu_count"]
            and current["swap_in"] == previous["swap_in"]
            and current["swap_out"] == previous["swap_out"])


def save_state(state):
    for path in (rt.RESULT / "operations" / "baseline_coordinator.json",
                 rt.RESULT / "operations" / "runs" /
                 f"baseline_{state['run_id']}.json"):
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
        tmp.write_text(json.dumps(state, indent=2, sort_keys=True) + "\n")
        tmp.replace(path)


def run_cell(cell, phase, approval_stage):
    log_dir = rt.RESULT / "logs" / cell
    log_dir.mkdir(parents=True, exist_ok=True)
    log = log_dir / f"baseline_{phase}_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')}.log"
    command = [str(rt.PYTHON), "-B", str(rt.HERE / "run_cell.py"),
               "--cell", cell, "--phase", phase,
               "--approval-stage", approval_stage]
    with log.open("x") as stream:
        result = subprocess.run(command, cwd=rt.HERE, env=rt.cell_env(cell),
                                stdout=stream, stderr=subprocess.STDOUT)
    return dict(celltype=cell, returncode=result.returncode, log=str(log))


def dispatch(cells, phase, stage, parallel):
    run_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    state = dict(run_id=run_id, stage=stage, phase=phase, status="running",
                 started_at=now(), pending=list(cells), active=[],
                 completed=[], failed=[], resource_checks=[])
    previous = resources()
    time.sleep(2)
    current = resources()
    state["resource_checks"].append(current)
    assert may_fill(previous, current), "Resource gate failed before dispatch"
    save_state(state)
    active = {}
    queue = iter(cells)
    failed = paused = False
    with ThreadPoolExecutor(max_workers=parallel) as pool:
        while True:
            while not failed and not paused and len(active) < parallel:
                if not state["pending"]:
                    break
                previous = current
                current = resources()
                if not may_fill(previous, current):
                    paused = True
                    break
                try:
                    cell = next(queue)
                except StopIteration:
                    break
                active[pool.submit(run_cell, cell, phase, stage)] = cell
                state["pending"].remove(cell)
                state["active"].append(cell)
                state["resource_checks"].append(current)
                save_state(state)
            if not active:
                break
            done, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in done:
                cell = active.pop(future)
                state["active"].remove(cell)
                try:
                    outcome = future.result()
                except Exception as error:
                    outcome = dict(celltype=cell, returncode=-1, error=repr(error))
                if outcome["returncode"] == 0:
                    expected = (rt.RESULT / "validation" /
                                f"baseline_preflight_{cell}.json") if phase == "preflight" else (
                                    rt.cell_root(cell) / "summary" / "baseline_validation.json")
                    if not expected.is_file() or json.loads(expected.read_text())["status"] != "passed":
                        outcome["returncode"] = -2
                        outcome["error"] = f"Missing complete cell validation: {expected}"
                    if phase == "preflight" and outcome["returncode"] == 0:
                        features = rt.RESULT / "validation" / f"baseline_rf_features_{cell}.json"
                        if not features.is_file() or json.loads(features.read_text())["status"] != "passed":
                            outcome["returncode"] = -3
                            outcome["error"] = f"Missing RF feature validation: {features}"
                if outcome["returncode"] == 0:
                    state["completed"].append(outcome)
                else:
                    state["failed"].append(outcome)
                    failed = True
            previous = current
            current = resources()
            state["resource_checks"].append(current)
            state["updated_at"] = now()
            save_state(state)
    state["status"] = ("failed_waiting_review" if failed else
                       "paused_resources_waiting_review" if paused else
                       "completed_waiting_review")
    state["finished_at"] = now()
    save_state(state)
    if failed or paused:
        raise RuntimeError(f"Baseline dispatch needs review: {rt.RESULT}/operations/baseline_coordinator.json")
    return state


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", choices=("audit", "preflight", "pilot", "batch", "aggregate"),
                        default="audit")
    parser.add_argument("--cells", nargs="*", choices=rt.CELLS)
    parser.add_argument("--max-parallel", type=int, default=1)
    args = parser.parse_args()
    rt.validate_static()
    cells = args.cells or []
    if args.phase == "audit":
        assert not cells and args.max_parallel == 1
        print(json.dumps(dict(status="passed", phase="audit", cells=len(rt.CELLS),
                              max_parallel=rt.CONFIG["max_parallel_cells"]),
                         sort_keys=True))
        return
    if args.phase == "aggregate":
        assert not cells and args.max_parallel == 1
        rt.require_approval("aggregate", rt.CELLS, 1)
        subprocess.run([str(rt.PYTHON), "-B", str(rt.HERE / "aggregate_top30.py")],
                       cwd=rt.HERE, check=True)
        subprocess.run([str(rt.PYTHON), "-B", str(rt.HERE / "plot_top30.py")],
                       cwd=rt.HERE, check=True)
        return
    assert cells and len(cells) == len(set(cells))
    if args.phase == "pilot":
        assert len(cells) == args.max_parallel == 1
    assert 1 <= args.max_parallel <= rt.CONFIG["max_parallel_cells"]
    rt.require_approval(args.phase, cells, args.max_parallel)
    state_path = rt.RESULT / "operations" / "baseline_coordinator.json"
    if state_path.exists():
        prior = json.loads(state_path.read_text())
        assert prior["status"] not in {"running", "failed_waiting_review",
                                       "paused_resources_waiting_review"}, (
                                           "Prior baseline coordinator needs review", state_path)
    lock_path = rt.RESULT / "operations" / "baseline_launcher.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        state = dispatch(cells, "preflight" if args.phase == "preflight"
                         else "execute", args.phase, args.max_parallel)
    print(json.dumps(state, sort_keys=True))


if __name__ == "__main__":
    main()
