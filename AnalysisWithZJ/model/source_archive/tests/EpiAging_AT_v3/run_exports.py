from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import subprocess,json
from datetime import datetime
from initialize import ROOT
from prepare_depth import MARKS
code=Path(__file__).resolve().parent
logs=ROOT.parent.parent/'logs/EpiAging_AT_v3'
status={'started_at':datetime.now().isoformat(),'tasks':{},'status':'running'}
def save():
    p=ROOT/'00_common/export_status.json';tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(status,indent=2));tmp.replace(p)
def run(mark):
    with (logs/f'export_{mark}.log').open('w') as f:
        return subprocess.run(['Rscript',str(code/'export_inputs.R'),str(ROOT),mark],stdout=f,stderr=subprocess.STDOUT).returncode
save()
with ThreadPoolExecutor(max_workers=2) as pool:
    futures={pool.submit(run,m):m for m in MARKS}
    for future in as_completed(futures):
        mark=futures[future];rc=future.result();status['tasks'][mark]={'returncode':rc,'finished_at':datetime.now().isoformat()};save()
        print(mark,rc,flush=True)
status['status']='completed' if all(x['returncode']==0 for x in status['tasks'].values()) else 'failed'
status['finished_at']=datetime.now().isoformat();save()
