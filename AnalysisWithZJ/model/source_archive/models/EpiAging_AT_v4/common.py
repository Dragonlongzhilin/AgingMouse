"""Shared frozen V4 configuration, atomic output and exact input transformation."""
import json
import os
import pickle
import random
import time
from pathlib import Path
from functools import partial
import numpy as np
import pandas as pd
import torch
from torch.utils.data import DataLoader, RandomSampler
from vendor import train_eat_5fold_v3 as core
from models.eat_cross_attention import V4Model

CODE = Path(__file__).resolve().parent
PROJECT = Path('/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model')
SOURCE = PROJECT / 'output/EpiAging_AT_v3_dual5fold'
CFG = json.loads((CODE/'configs/model_v4.yaml').read_text())
MARKS = CFG['marks']
PROBS = ['prob_unchanged','prob_up','prob_down']
CAUTION = json.loads((CODE/'configs/evaluation.yaml').read_text())['caveat']
RF_PARAMS = dict(n_estimators=1000,max_depth=None,min_samples_split=2,min_samples_leaf=2,max_features='sqrt',class_weight='balanced_subsample',n_jobs=8)
sha = core.file_sha256
save = core.save_json

def now(): return time.strftime('%Y-%m-%dT%H:%M:%S%z')

def setup():
    torch.set_num_threads(8)
    torch.set_num_interop_threads(1)

def freeze(path, data):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    value=json.dumps(data,indent=2,allow_nan=False)+'\n'
    if path.exists(): assert path.read_text()==value, f'Frozen input changed: {path}'
    else: path.write_text(value)

def write_tsv(frame,path):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_name(path.name+'.tmp')
    frame.to_csv(tmp,sep='\t',index=False,compression='gzip' if path.suffix=='.gz' else None)
    tmp.replace(path)

def code_signature():
    return {str(p.relative_to(CODE)):sha(p) for p in sorted(CODE.rglob('*')) if p.is_file() and p.suffix in ('.py','.yaml','.sh','.R')}

def source_paths(cell):
    d=SOURCE/'01_processed'/cell
    return {'dataset':d/'dataset.pt','metadata':d/'gene_metadata.tsv','schema':SOURCE/'00_common/feature_schema.json','qc':d/'dataset_qc/summary.json','provenance':d/'dataset_qc/source_manifest.tsv'}

def load_dataset(cell):
    paths=source_paths(cell)
    raw=torch.load(paths['dataset'],map_location='cpu',weights_only=True)
    assert raw['marks']==MARKS and raw['feature_names']==['m3','m27','dist_to_tss_kb','rel_gene_start','overlap_gene']
    assert raw['feature_schema_sha256']==sha(paths['schema'])
    assert len(set(raw['gene_ids']))==len(raw['gene_ids'])
    obj=dict(raw); obj['modalities']={}
    for mark in MARKS:
        m=dict(raw['modalities'][mark]); x=m['tokens'].numpy(); valid=m['valid_mask'].numpy()
        assert np.isfinite(x[valid]).all() and (x[valid,:2]>=0).all()
        assert np.all(np.diff(m['offsets'].numpy())<=256)
        out=np.zeros_like(x)
        out[valid,:2]=np.log1p(x[valid,:2].astype(np.float64))
        out[valid,2:]=x[valid,2:]
        m['tokens']=torch.from_numpy(out); obj['modalities'][mark]=m
    obj['feature_names']=['log1p_m3','log1p_m27']+raw['feature_names'][2:]
    return obj

def cohort(root,cell): return pd.read_csv(root/'cohorts'/cell/'cohort.tsv',sep='\t')

def indices(frame,fold):
    train=frame.loc[frame.fold!=fold,'dataset_index'].astype(int).tolist()
    test=frame.loc[frame.fold==fold,'dataset_index'].astype(int).tolist()
    return train,test

def link(path,target):
    path=Path(path); target=Path(target)
    if path.is_symlink() or path.exists(): assert path.resolve()==target.resolve()
    else: path.symlink_to(os.path.relpath(target,path.parent))

def loader(obj,idx,marks,scalers,shuffle=False,generator=None,workers=2,batch_size=64):
    # Keep only selected genes and modalities in worker payload; use compact packed tensors.
    packed=dict(obj); packed['marks']=marks
    packed['gene_ids']=[obj['gene_ids'][i] for i in idx]
    packed['labels']=obj['labels'][idx].clone(); packed['modalities']={}
    for mark in marks:
        m=obj['modalities'][mark]; spans=[tuple(map(int,m['offsets'][i:i+2])) for i in idx]
        lengths=[b-a for a,b in spans]
        packed['modalities'][mark]={'tokens':torch.cat([m['tokens'][a:b] for a,b in spans]),
          'valid_mask':torch.cat([m['valid_mask'][a:b] for a,b in spans]),
          'offsets':torch.tensor([0]+np.cumsum(lengths).tolist()),'modality_present':m['modality_present'][idx].clone()}
    ds=core.EATSequenceDataset(packed,range(len(idx)),marks,scalers)
    options={'multiprocessing_context':'spawn','persistent_workers':True} if workers else {}
    sampler=RandomSampler(ds,generator=generator) if shuffle else None
    return DataLoader(ds,batch_size=batch_size,sampler=sampler,generator=torch.Generator().manual_seed(314159),num_workers=workers,
        collate_fn=partial(core.collate_fn,marks=marks),**options)

def make_model(marks,seed):
    core.set_seed(seed)
    full=V4Model(MARKS)
    if marks==MARKS: return full
    common=full.state_dict()
    model=V4Model(marks)
    model.load_state_dict({k:common[k] for k in model.state_dict()})
    return model

def mark_list(method):
    if method.startswith('single/'): return [method.split('/')[1]]
    if method.startswith('lomo/'): return [m for m in MARKS if m!=method.split('/')[1]]
    return MARKS

def all_methods(): return ['full','rf_full']+['single/'+m for m in MARKS]+['lomo/'+m for m in MARKS]+['masking/'+m for m in MARKS]

def status(root,cell,stage,**kw):
    p=root/'status'/f'{cell}.json'; p.parent.mkdir(parents=True,exist_ok=True)
    save(dict(celltype=cell,stage=stage,updated_at=now(),pid=os.getpid(),**kw),p)
    print(json.dumps(dict(celltype=cell,stage=stage,**kw)),flush=True)

def fold_signature(root,cell,method,fold,marks,extra=None):
    return dict(execution_sha256=sha(root/'manifest/execution.json'),cohort_sha256=sha(root/'cohorts'/cell/'cohort.tsv'),
        method=method,fold=fold,marks=marks,scaler_sha256=sha(root/'splits'/cell/f'fold_{fold:02d}'/'scaler.pkl'),extra=extra)

def predictions(result,obj,test,fold,path):
    frame=pd.DataFrame({'gene_id':[obj['gene_ids'][i] for i in test], 'true_label':obj['labels'][test].numpy(),
        'pred_label':result['probs'].argmax(1),'fold':fold})
    assert frame.gene_id.tolist()==result['genes']
    for i,c in enumerate(PROBS): frame[c]=result['probs'][:,i]
    write_tsv(frame,path); return frame

@torch.inference_mode()
def evaluate(model,dl,criterion,mask=None,attention=False):
    model.eval(); probs=[]; genes=[]; truths=[]; aggs=[]; crosses=[]; presents=[]; loss_sum=weight_sum=0.
    for b in dl:
        if mask:
            mod=b['modalities'][mask]; mod['x'].zero_(); mod['padding_mask'].fill_(True); mod['modality_present'].fill_(False)
        out=model(b['modalities']); p=out['logits'].softmax(-1)
        loss=criterion(out['logits'],b['label']); weight=float(criterion.weight[b['label']].sum())
        assert torch.isfinite(p).all() and torch.isfinite(loss)
        present=torch.stack([b['modalities'][m]['modality_present'] for m in model.marks],1)
        a=out['attn_weights']; c=out['cross_attention']
        assert torch.all(a[~present]==0) and torch.allclose(a.sum(1),present.any(1).float(),atol=1e-6)
        assert c.shape[1:]==(4,len(model.marks),len(model.marks))
        assert torch.allclose(c.sum(-1),present[:,None,:].expand(-1,4,-1).float(),atol=1e-6)
        assert torch.all(c.masked_select(~present[:,None,None,:])==0)
        loss_sum+=float(loss)*weight; weight_sum+=weight
        probs.append(p.numpy()); genes.extend(b['gene']); truths.extend(b['label'].tolist())
        if attention: aggs.append(a.numpy()); crosses.append(c.numpy()); presents.append(present.numpy())
    p=np.concatenate(probs); metrics=core.evaluate_predictions(np.array(truths),p.argmax(1),p); metrics['loss']=loss_sum/weight_sum
    result=dict(probs=p,genes=genes,metrics=metrics)
    if attention: result.update(aggregation=np.concatenate(aggs),cross=np.concatenate(crosses),present=np.concatenate(presents))
    return result
