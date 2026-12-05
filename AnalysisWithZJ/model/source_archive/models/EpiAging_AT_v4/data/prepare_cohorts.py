import pickle
import random
import subprocess
from collections import Counter
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from common import *

RNA=Path('/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag/2.rnaLevel/differentialGeneAnalysis/RNA.edgeR.list.rds')

def prepare(root,cell):
    out=root/'cohorts'/cell; out.mkdir(parents=True,exist_ok=True)
    paths=source_paths(cell)
    source_sign={k:dict(path=str(v),sha256=sha(v)) for k,v in paths.items()}
    source_sign['RNA']={'path':str(RNA),'sha256':sha(RNA)}
    assert source_sign['dataset']['sha256']==json.loads((CODE/'configs/cohort.yaml').read_text())['accepted_dataset_sha256'][cell]
    if (out/'validation.json').exists():
        old=json.loads((out/'validation.json').read_text())
        assert old['sources']==source_sign
        for name,digest in old['files'].items(): assert sha(root/name)==digest
        return load_dataset(cell)
    obj=load_dataset(cell)
    tissue,ct=obj['tissue'],obj['celltype']
    rna=out/'rna_statistics.tsv'
    if not rna.exists(): subprocess.run(['Rscript',str(CODE/'data/export_rna.R'),tissue,ct,str(rna)],check=True)
    stats=pd.read_csv(rna,sep='\t',float_precision='round_trip').set_index('gene_id')
    meta=pd.read_csv(paths['metadata'],sep='\t').set_index('gene_id')
    frame=stats.loc[obj['gene_ids']].reset_index()
    assert len(frame)==len(obj['gene_ids']) and frame.gene_id.is_unique
    assert np.isfinite(frame[['fdr','PValue','logFC']]).all().all()
    assert frame.fdr.between(0,1).all() and frame.PValue.between(0,1).all()
    assert not meta.loc[obj['gene_ids'],'missing_rna_stat'].any()
    for col in ['fdr','logFC']: assert np.allclose(frame[col],meta.loc[obj['gene_ids'],col],rtol=1e-12,atol=1e-14)
    labels=np.where((frame.fdr<.05)&(frame.logFC>.3),1,np.where((frame.fdr<.05)&(frame.logFC<-.3),2,0))
    assert np.array_equal(labels,obj['labels'].numpy())
    frame['label']=labels;frame['dataset_index']=range(len(frame));frame['abs_logFC']=frame.logFC.abs()
    unchanged=frame[frame.label==0].sort_values(['fdr','PValue','abs_logFC','gene_id'],ascending=[False,False,True,True]).copy()
    unchanged['unchanged_rank']=range(1,len(unchanged)+1)
    pool=unchanged.iloc[:len(unchanged)//2]
    deg=frame[frame.label!=0];target=round(.5*len(deg));n=min(target,len(pool))
    sample=random.Random(42).sample(pool.gene_id.tolist(),n) if n<len(pool) else pool.gene_id.tolist()
    order={g:i for i,g in enumerate(sample)}
    unchanged['in_pool']=unchanged.unchanged_rank<=len(pool)
    unchanged['sampling_order']=unchanged.gene_id.map(order).astype('Int64')
    unchanged['selected']=unchanged.gene_id.isin(sample)
    write_tsv(unchanged,out/'unchanged_ranking.tsv.gz')
    chosen=frame[frame.gene_id.isin(sample)|(frame.label!=0)].sort_values('gene_id').reset_index(drop=True)
    chosen['selection_reason']=np.where(chosen.label==0,'least_significant_half_seed42','all_DEG')
    chosen['sampling_order']=chosen.gene_id.map(order).astype('Int64'); chosen['fold']=0
    assert min(Counter(chosen.label).values())>=5 and set(chosen.label)=={0,1,2}
    for fold,(_,te) in enumerate(StratifiedKFold(5,shuffle=True,random_state=42).split(chosen,chosen.label),1): chosen.loc[te,'fold']=fold
    write_tsv(chosen,out/'cohort.tsv')
    checks=[]
    for fold in range(1,6):
        tr,te=indices(chosen,fold); assert not set(tr)&set(te)
        assert set(obj['labels'][tr].tolist())==set(obj['labels'][te].tolist())=={0,1,2}
        d=root/'splits'/cell/f'fold_{fold:02d}';d.mkdir(parents=True,exist_ok=True)
        scalers=core.fit_scalers(obj,tr,MARKS)
        with (d/'scaler.pkl').open('wb') as stream: pickle.dump(scalers,stream)
        record=dict(fold=fold,train=len(tr),heldout=len(te),train_classes=dict(Counter(obj['labels'][tr].tolist())),heldout_classes=dict(Counter(obj['labels'][te].tolist())),class_weights=core.compute_class_weights(obj['labels'][tr].numpy()).tolist(),scaler_fit='training valid bins only')
        freeze(d/'metadata.json',record); checks.append(record)
    present=np.column_stack([obj['modalities'][m]['modality_present'][chosen.dataset_index.tolist()].numpy() for m in MARKS])
    coverage=[]
    for method in all_methods():
        marks=mark_list(method)
        if method.startswith('masking/'): marks=[m for m in MARKS if m!=method.split('/')[1]]
        coverage.append(dict(method=method,all_input_missing=int((~present[:,[MARKS.index(m) for m in marks]].any(1)).sum())))
    write_tsv(pd.DataFrame(coverage),out/'method_coverage.tsv')
    files=[p for d in [out,root/'splits'/cell] for p in d.rglob('*') if p.is_file()]
    save(dict(status='passed',sources=source_sign,files={str(p.relative_to(root)):sha(p) for p in files},n_genes=len(chosen),classes=dict(Counter(chosen.label)),unchanged_pool=len(pool),target_unchanged=target,actual_unchanged=n,missing_by_mark={m:int((~present[:,i]).sum()) for i,m in enumerate(MARKS)},folds=checks),out/'validation.json')
    return obj
