"""One sequential complete celltype suite per worker, at most three workers per batch."""
import argparse
import fcntl
import subprocess
import sys
import traceback
from common import *
from data.prepare_cohorts import prepare
import train_transformer
import train_rf
import evaluate_masking
import analyze_attention
import summarize_results

def initialize(root):
    (root/'manifest').mkdir(parents=True,exist_ok=True);(root/'status').mkdir(exist_ok=True)
    freeze(root/'manifest/execution.json',dict(code=code_signature(),configs={p.name:json.loads(p.read_text()) for p in sorted((CODE/'configs').glob('*.yaml'))},caution=CAUTION))

def worker(root,cell):
    with (root/'status'/f'{cell}.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        try:
            obj=prepare(root,cell)
            proof=json.loads((root/'manifest/preflight.json').read_text());assert proof['status']=='passed' and proof['execution_sha256']==sha(root/'manifest/execution.json')
            for method in ['full','rf_full']+['single/'+m for m in MARKS]+['lomo/'+m for m in MARKS]:
                (train_rf.run(root,cell,obj) if method=='rf_full' else train_transformer.run(root,cell,obj,method))
                summarize_results.run(root,cell,partial=True)
            evaluate_masking.run(root,cell,obj);analyze_attention.run(root,cell);summarize_results.run(root,cell)
            status(root,cell,'completed',state='completed',completed_at=now())
        except BaseException as e:
            status(root,cell,'failed',state='failed',error=repr(e),traceback=traceback.format_exc());raise

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--celltypes',nargs='+',default=['muscle_Myonuclei']);p.add_argument('--release-after-pilot-review',action='store_true');p.add_argument('--worker',action='store_true');p.add_argument('--prepare',action='store_true');p.add_argument('--preflight',action='store_true');args=p.parse_args()
    setup();initialize(args.root)
    configured=json.loads((CODE/'configs/top30.yaml').read_text())
    assert len(set(args.celltypes))==len(args.celltypes) and set(args.celltypes)<=set(configured['celltypes'])
    if args.prepare:
        for cell in args.celltypes: prepare(args.root,cell)
        return
    if args.preflight:
        from preflight import run
        run(args.root,args.celltypes);return
    if args.worker:
        assert len(args.celltypes)==1;worker(args.root,args.celltypes[0]);return
    # Initial pilot authorization is frozen; a later launch must explicitly authorize remaining cells.
    assert set(args.celltypes)<=set(configured['authorized_now']) or args.release_after_pilot_review, 'Remaining celltypes require explicit release after pilot output review'
    with (args.root/'status/coordinator.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        proof=json.loads((args.root/'manifest/preflight.json').read_text());assert proof['status']=='passed' and proof['execution_sha256']==sha(args.root/'manifest/execution.json')
        logs=PROJECT/'logs/EpiAging_AT_v4'/args.root.name;logs.mkdir(parents=True,exist_ok=True)
        for offset in range(0,len(args.celltypes),3):
            active=[]
            for cell in args.celltypes[offset:offset+3]:
                stream=(logs/f'{cell}.log').open('a')
                process=subprocess.Popen([sys.executable,str(CODE/'run_suite.py'),'--root',str(args.root),'--celltypes',cell,'--worker'],stdout=stream,stderr=subprocess.STDOUT,stdin=subprocess.DEVNULL)
                fields=Path('/proc',str(process.pid),'stat').read_text().rsplit(')',1)[1].split()
                save(dict(pid=process.pid,start_ticks=int(fields[19]),launched_at=now(),log=str(logs/f'{cell}.log')),args.root/'status'/f'{cell}_launch.json')
                active.append((cell,process,stream))
            codes=[]
            for cell,process,stream in active:codes.append((cell,process.wait()));stream.close()
            save(dict(batch=offset//3+1,results=dict(codes),updated_at=now()),args.root/'status/batch.json')
            if any(code for _,code in codes):raise RuntimeError(f'Batch failed: {codes}')
        save(dict(status='completed',celltypes=args.celltypes,completed_at=now()),args.root/'status/coordinator.json')

if __name__=='__main__':main()
