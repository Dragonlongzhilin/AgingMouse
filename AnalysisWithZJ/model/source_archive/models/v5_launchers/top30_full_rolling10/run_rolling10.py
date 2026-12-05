"""Adopt the four-cell V5 Full batch and keep at most ten cells active.

This coordinator lives outside the frozen V5 core and launcher hash roots. It
runs the existing run_cell.py unchanged and never invokes a test stage twice.
"""
import argparse
import fcntl
import json
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

PROJECT = Path('/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model')
LAUNCHER = PROJECT / 'code/models/v5_launchers/top30_full_20260923'
sys.path.insert(0, str(LAUNCHER))
import runtime as rt

RESULT = rt.RESULT
OPERATIONS = RESULT / 'operations'
CONTROL = OPERATIONS / 'rolling10'
HANDOFF = CONTROL / 'handoff.json'
STATE = CONTROL / 'state.json'
OLD_PID = 3766173
OLD_RUN_ID = '20260923T125153973037Z'
MAX_PARALLEL = 10
EXISTING = {'colon_Colonic_epithelial_cells', 'colon_Goblet_cells'}
ALL_BATCH = [cell for cell in rt.CELLS if cell not in EXISTING]


def now():
    return datetime.now(timezone.utc).isoformat()


def atomic_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + '.tmp')
    temp.write_text(json.dumps(value, indent=2, sort_keys=True, ensure_ascii=False) + '\n')
    temp.replace(path)


def proc_info(pid):
    try:
        content = (Path('/proc') / str(pid) / 'stat').read_text()
        parts = content[content.rfind(')') + 2:].split()
        return dict(pid=pid, state=parts[0], ppid=int(parts[1]), starttime=int(parts[19]))
    except (FileNotFoundError, ProcessLookupError, PermissionError):
        return None


def cmdline(pid):
    try:
        return (Path('/proc') / str(pid) / 'cmdline').read_bytes().replace(b'\0', b' ').decode()
    except (FileNotFoundError, ProcessLookupError, PermissionError):
        return ''


def live(identity):
    observed = proc_info(identity['pid'])
    return (observed is not None and observed['starttime'] == identity['starttime']
            and observed['state'] not in {'Z', 'X'})


def worker_processes():
    found = {}
    for path in Path('/proc').iterdir():
        if not path.name.isdecimal():
            continue
        pid = int(path.name)
        command = cmdline(pid)
        if 'run_cell.py' not in command or '--cell ' not in command:
            continue
        tokens = command.split()
        if '--cell' not in tokens:
            continue
        cell = tokens[tokens.index('--cell') + 1]
        identity = proc_info(pid)
        if identity and identity['state'] not in {'Z', 'X'}:
            found.setdefault(cell, []).append(identity)
    return found


def capture(write=False):
    rt.validate_static()
    old = json.loads((OPERATIONS / 'coordinator.json').read_text())
    assert old['run_id'] == OLD_RUN_ID and old['status'] == 'running', old
    assert len(old['active']) == 4 and len(old['pending']) == 24
    assert not old['completed'] and not old['failed']
    assert set(old['active'] + old['pending']) == set(ALL_BATCH)
    parent = proc_info(OLD_PID)
    assert parent is not None and parent['state'] not in {'Z', 'X'}
    workers = worker_processes()
    assert set(old['active']) <= set(workers)
    adopted = {}
    for cell in old['active']:
        matches = [item for item in workers[cell] if item['ppid'] == OLD_PID]
        assert len(matches) == 1, (cell, matches)
        root = rt.cell_root(cell)
        assert not list((root / 'full').glob('fold_*/test_evaluation_started.json'))
        logs = sorted((RESULT / 'logs' / cell).glob('execute_*.log'))
        assert len(logs) == 1, (cell, logs)
        adopted[cell] = dict(**matches[0], origin='original_batch', log=str(logs[0]))
    progress = {}
    for cell in old['active']:
        full = rt.cell_root(cell) / 'full'
        progress[cell] = dict(
            checkpoint_folds=len(list(full.glob('fold_*/best_model.pt'))),
            validated_folds=len(list(full.glob('fold_*/validation_metrics.json'))),
            test_receipt_folds=len(list(full.glob('fold_*/test_evaluation_receipt.json'))))
    snapshot = dict(captured_at=now(), original_parent=parent,
                    original_run=old, adopted=adopted, fold_progress=progress,
                    pending=list(old['pending']), all_batch=ALL_BATCH)
    if write:
        assert parent['state'] in {'T', 't'}, 'Stop the original parent before snapshot'
        assert not HANDOFF.exists(), HANDOFF
        atomic_json(HANDOFF, snapshot)
    return snapshot


def validated(cell):
    root = rt.cell_root(cell)
    path = root / 'summary/validation.json'
    if not path.is_file():
        return False
    result = json.loads(path.read_text())
    return (result.get('status') == 'passed' and result.get('celltype') == cell
            and result.get('folds') == 5
            and len(list((root / 'full').glob('fold_*/test_evaluation_receipt.json'))) == 5
            and len(list((root / 'summary/figures').glob('*.png'))) == 2)


def snapshot_resources():
    values = {}
    with Path('/proc/meminfo').open() as stream:
        for line in stream:
            key, value = line.split(':', 1)
            if key in {'MemAvailable', 'SwapFree', 'SwapTotal'}:
                values[key] = round(int(value.split()[0]) / 1024**2, 3)
    return dict(at=now(), load_average=os.getloadavg(),
                available_memory_gib=values.get('MemAvailable'),
                swap_free_gib=values.get('SwapFree'),
                swap_total_gib=values.get('SwapTotal'))


def save_state(state):
    state['updated_at'] = now()
    state['resource'] = snapshot_resources()
    assert len(state['active']) <= MAX_PARALLEL
    identities = (list(state['active']) + list(state['pending']) +
                  [item['celltype'] for item in state['completed']] +
                  [item['celltype'] for item in state['failed']])
    assert len(identities) == len(set(identities)) == len(ALL_BATCH), identities
    atomic_json(STATE, state)
    public = dict(run_id=state['run_id'], stage='batch_train',
                  status=state['status'], max_parallel=MAX_PARALLEL,
                  handoff_from=OLD_RUN_ID, active=list(state['active']),
                  pending=list(state['pending']), completed=state['completed'],
                  failed=state['failed'], started_at=state['started_at'],
                  updated_at=state['updated_at'], resource=state['resource'])
    if 'finished_at' in state:
        public['finished_at'] = state['finished_at']
    atomic_json(OPERATIONS / 'coordinator.json', public)
    atomic_json(OPERATIONS / 'runs' / f"{state['run_id']}.json", public)


def mark_old_run(state):
    path = OPERATIONS / 'runs' / f'{OLD_RUN_ID}.json'
    if path.is_file():
        old = json.loads(path.read_text())
        assert old['run_id'] == OLD_RUN_ID
        old['status'] = 'handed_off_to_rolling10'
        old['handoff_to'] = state['run_id']
        old['handoff_at'] = now()
        atomic_json(path, old)


def launch(cell, state, handles):
    assert cell in ALL_BATCH and cell not in state['active']
    assert not validated(cell)
    root = rt.cell_root(cell)
    assert not list((root / 'full').glob('fold_*/test_evaluation_started.json'))
    workers = worker_processes().get(cell, [])
    assert len(workers) <= 1, (cell, workers)
    if workers:
        identity = workers[0]
        origin = 'recovered_existing'
        logs = sorted((RESULT / 'logs' / cell).glob('execute*.log'))
        log = str(logs[-1]) if logs else ''
    else:
        log_dir = RESULT / 'logs' / cell
        log_dir.mkdir(parents=True, exist_ok=True)
        log_path = log_dir / f"execute_rolling10_{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ')}.log"
        with log_path.open('x') as stream:
            process = subprocess.Popen(
                [str(rt.PYTHON), '-B', str(LAUNCHER / 'run_cell.py'),
                 '--cell', cell, '--phase', 'execute', '--approval-stage', 'batch_train'],
                cwd=LAUNCHER, env=rt.cell_env(cell), stdout=stream,
                stderr=subprocess.STDOUT, start_new_session=True)
        identity = proc_info(process.pid)
        assert identity is not None
        handles[cell] = process
        origin = 'rolling10'
        log = str(log_path)
    state['active'][cell] = dict(**identity, origin=origin, log=log,
                                 started_at=now())
    state['pending'].remove(cell)
    save_state(state)


def run():
    CONTROL.mkdir(parents=True, exist_ok=True)
    with (OPERATIONS / 'launcher.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        handoff = json.loads(HANDOFF.read_text())
        assert handoff['original_parent']['pid'] == OLD_PID
        assert not live(handoff['original_parent']), 'Original coordinator still running'
        assert handoff['all_batch'] == ALL_BATCH
        rt.require_approval('batch_train', ALL_BATCH, MAX_PARALLEL)
        handles = {}
        if STATE.exists():
            state = json.loads(STATE.read_text())
            assert state['status'] == 'running' and state['handoff_from'] == OLD_RUN_ID
        else:
            adopted_active, adopted_completed = {}, []
            for cell, item in handoff['adopted'].items():
                if live(item):
                    adopted_active[cell] = item
                else:
                    assert validated(cell), ('Adopted worker ended without validation', cell)
                    adopted_completed.append(dict(celltype=cell, returncode=0,
                                                  log=item['log'], completed_at=now(),
                                                  origin='original_batch'))
            state = dict(run_id=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ'),
                         stage='batch_train', status='running',
                         handoff_from=OLD_RUN_ID, max_parallel=MAX_PARALLEL,
                         started_at=now(), active=adopted_active,
                         pending=handoff['pending'], completed=adopted_completed,
                         failed=[])
            mark_old_run(state)
            save_state(state)
        print(json.dumps(dict(event='controller_started', run_id=state['run_id'],
                              active=len(state['active']), pending=len(state['pending']))), flush=True)
        while True:
            changed = False
            for cell, identity in list(state['active'].items()):
                process = handles.get(cell)
                returncode = process.poll() if process else None
                if returncode is None and live(identity):
                    continue
                if returncode not in (None, 0) or not validated(cell):
                    failure = dict(celltype=cell, returncode=returncode,
                                   log=identity['log'], checked_at=now(),
                                   reason='worker_exited_without_passed_final_validation')
                    state['failed'].append(failure)
                    state['stop_new'] = True
                    print(json.dumps(dict(event='failed', **failure)), flush=True)
                else:
                    completed = dict(celltype=cell, returncode=0,
                                     log=identity['log'], completed_at=now(),
                                     origin=identity['origin'])
                    state['completed'].append(completed)
                    print(json.dumps(dict(event='completed', **completed)), flush=True)
                del state['active'][cell]
                handles.pop(cell, None)
                changed = True
            if changed:
                save_state(state)
            if not state.get('stop_new'):
                while len(state['active']) < MAX_PARALLEL and state['pending']:
                    cell = state['pending'][0]
                    if validated(cell):
                        state['pending'].pop(0)
                        state['completed'].append(dict(celltype=cell, returncode=0,
                                                       log='', completed_at=now(),
                                                       origin='preexisting_validated'))
                        save_state(state)
                        continue
                    launch(cell, state, handles)
                    print(json.dumps(dict(event='launched', celltype=cell,
                                          active=len(state['active']),
                                          pending=len(state['pending']))), flush=True)
            if not state['active']:
                state['finished_at'] = now()
                state['status'] = ('failed_waiting_review' if state['failed']
                                   else 'completed_waiting_review')
                save_state(state)
                print(json.dumps(dict(event='controller_finished',
                                      status=state['status'],
                                      completed=len(state['completed']),
                                      failed=len(state['failed']),
                                      pending=len(state['pending']))), flush=True)
                if state['failed']:
                    raise SystemExit(1)
                assert len(state['completed']) == len(ALL_BATCH) == 28
                return
            save_state(state)
            time.sleep(10)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--snapshot', action='store_true')
    parser.add_argument('--run', action='store_true')
    args = parser.parse_args()
    assert sum((args.check, args.snapshot, args.run)) == 1
    if args.check or args.snapshot:
        info = capture(write=args.snapshot)
        print(json.dumps(dict(status='passed', original_pid=OLD_PID,
                              parent_state=info['original_parent']['state'],
                              adopted={cell: item['pid'] for cell, item in info['adopted'].items()},
                              pending=len(info['pending']), written=args.snapshot)))
    else:
        run()


if __name__ == '__main__':
    main()
