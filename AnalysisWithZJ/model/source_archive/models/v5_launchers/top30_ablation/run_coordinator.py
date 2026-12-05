"""Bounded Top30 masking preflight, pilot and batch coordinator."""
import argparse
import fcntl
import json
import os
import shutil
import subprocess
import time
from collections import deque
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
    disk = shutil.disk_usage(rt.ROOT)
    return dict(at=now(), cpu_count=os.cpu_count(), load=os.getloadavg(),
                available_memory_gib=memory["MemAvailable"],
                disk_free_gib=disk.free / 1024**3,
                swap_free_gib=memory["SwapFree"],
                swap_total_gib=memory["SwapTotal"],
                swap_in=swap["pswpin"], swap_out=swap["pswpout"])


def resource_ok(previous, current):
    return (current["cpu_count"] >= 1
            and current["available_memory_gib"] >= 128
            and current["disk_free_gib"] >= 200
            and current["load"][0] <= 0.85 * current["cpu_count"]
            and current["swap_in"] == previous["swap_in"]
            and current["swap_out"] == previous["swap_out"])


def save_state(state):
    path = rt.OPERATIONS / "coordinator.json"
    rt.OPERATIONS.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temp.write_text(json.dumps(state, indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def run_one(cell, phase):
    log_dir = rt.OPERATIONS / "logs" / cell
    log_dir.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    log_path = log_dir / f"{phase}_{stamp}.log"
    command = [str(rt.PYTHON), "-B", str(rt.HERE / "run_cell.py"),
               "--cell", cell, "--phase",
               "preflight" if phase == "preflight" else "execute"]
    with log_path.open("x") as stream:
        result = subprocess.run(command, cwd=rt.HERE, env=rt.cell_env(),
                                stdout=stream, stderr=subprocess.STDOUT)
    return dict(celltype=cell, returncode=result.returncode, log=str(log_path))


def dispatch(cells, phase, parallel):
    previous = resources()
    time.sleep(2)
    current = resources()
    assert resource_ok(previous, current), "Resource gate failed before dispatch"
    queue = deque(cells)
    state = dict(run_id=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ"),
                 phase=phase, status="running", started_at=now(),
                 pending=list(cells), active=[], completed=[], failed=[],
                 resource_checks=[current])
    save_state(state)
    active = {}
    failed = paused = False
    with ThreadPoolExecutor(max_workers=parallel) as pool:
        while queue or active:
            while queue and len(active) < parallel and not (failed or paused):
                previous, current = current, resources()
                if not resource_ok(previous, current):
                    paused = True
                    break
                cell = queue.popleft()
                active[pool.submit(run_one, cell, phase)] = cell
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
                    if phase == "preflight":
                        with open(outcome["log"]) as stream:
                            text = stream.read()
                        if '"status": "passed"' not in text:
                            outcome["returncode"] = -2
                            outcome["error"] = "Missing passed preflight record"
                    else:
                        path = rt.ROOT / "run_records/top30" / cell / "masking/validation.json"
                        if not path.is_file() or json.loads(path.read_text())["status"] != "passed":
                            outcome["returncode"] = -2
                            outcome["error"] = f"Missing masking acceptance: {path}"
                if outcome["returncode"] == 0:
                    state["completed"].append(outcome)
                else:
                    state["failed"].append(outcome)
                    failed = True
            previous, current = current, resources()
            state["resource_checks"].append(current)
            state["updated_at"] = now()
            save_state(state)
    state["status"] = ("failed_waiting_review" if failed else
                       "paused_resources_waiting_review" if paused else
                       "completed")
    state["finished_at"] = now()
    save_state(state)
    if failed or paused:
        raise RuntimeError(f"Masking dispatch requires review: {rt.OPERATIONS}")
    return state


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--phase", choices=("audit", "preflight", "pilot", "batch"),
                        default="audit")
    parser.add_argument("--cells", nargs="*", choices=rt.CELLS)
    parser.add_argument("--max-parallel", type=int, default=1)
    args = parser.parse_args()
    rt.validate_static()
    if args.phase == "audit":
        assert not args.cells and args.max_parallel == 1
        print(json.dumps(dict(status="passed", cells=30, conditions=900,
                              max_parallel=rt.CONFIG["max_parallel_cells"]),
                         sort_keys=True))
        return
    cells = args.cells or list(rt.CELLS)
    assert cells and len(cells) == len(set(cells))
    assert 1 <= args.max_parallel <= rt.CONFIG["max_parallel_cells"]
    if args.phase == "pilot":
        assert cells == [rt.CONFIG["pilot_cell"]] and args.max_parallel == 1
    lock_path = rt.OPERATIONS / "launcher.lock"
    rt.OPERATIONS.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        state_path = rt.OPERATIONS / "coordinator.json"
        if state_path.exists():
            prior = json.loads(state_path.read_text())
            assert prior["status"] not in {"running", "failed_waiting_review",
                                           "paused_resources_waiting_review"}, (
                                               "Prior run needs review", state_path)
        result = dispatch(cells, args.phase, args.max_parallel)
    print(json.dumps(dict(status=result["status"], phase=args.phase,
                          completed=len(result["completed"]),
                          failed=len(result["failed"]),
                          pending=len(result["pending"])), sort_keys=True))


if __name__ == "__main__":
    main()
