from pathlib import Path
import json,random
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold,train_test_split
from initialize import ROOT,sha

SEED=42
def downsample(indices,y,seed=SEED):
    rng=random.Random(seed)
    deg=[int(i) for i in indices if y[i] in (1,2)];unchanged=[int(i) for i in indices if y[i]==0]
    keep=min(int(round(0.5*len(deg))),len(unchanged))
    result=deg+rng.sample(unchanged,keep);rng.shuffle(result)
    return np.array(result,dtype=int)

def split_a(y):
    last=None
    for k in [5,4,3]:
        if min(np.bincount(y,minlength=3))<k:continue
        folds=[]
        try:
            for f,(dev,test) in enumerate(StratifiedKFold(k,shuffle=True,random_state=SEED).split(np.arange(len(y)),y),1):
                train,val=train_test_split(dev,test_size=0.2,stratify=y[dev],random_state=SEED)
                retained=downsample(train,y)
                assert all(len(np.unique(y[x]))==3 for x in [test,val,retained])
                folds.append((f,dev,test,train,val,retained))
            return k,folds
        except (ValueError,AssertionError) as e:last=str(e)
    raise ValueError('Insufficient class counts for >=3 folds and inner split: '+str(last))

def main():
    reg=pd.read_csv(ROOT/'00_common/celltype_registry.tsv',sep='\t')
    rows=[]
    for key in reg.loc[reg.include,'celltype_id']:
        meta=pd.read_csv(ROOT/'01_processed'/key/'gene_metadata.tsv',sep='\t');y=meta.label.to_numpy();ids=meta.gene_id.to_numpy()
        out=ROOT/'03_celltypes'/key/'scheme_A_optimized_outer5fold/splits';out.mkdir(parents=True,exist_ok=True)
        try:k,folds=split_a(y)
        except ValueError as e:
            (out/'split_unavailable.json').write_text(json.dumps({'reason':str(e),'class_counts':meta.type.value_counts().to_dict()},indent=2))
            rows.append(dict(celltype_id=key,status='unavailable',reason=str(e)));continue
        outer=[];inner=[];downs=[];counts=[]
        tests=[]
        for f,dev,test,train,val,retained in folds:
            assert not (set(test)&set(dev)) and set(test)|set(dev)==set(range(len(y)))
            assert set(train)|set(val)==set(dev) and not(set(train)&set(val))
            assert set(retained)<=set(train)
            assert {int(i) for i in train if y[i] in (1,2)} <=set(retained)
            for role,ix in [('development',dev),('test',test)]:
                outer.extend(dict(fold=f,gene_id=ids[i],label=int(y[i]),role=role) for i in ix)
            for role,ix in [('train',train),('validation',val)]:
                inner.extend(dict(fold=f,gene_id=ids[i],label=int(y[i]),role=role) for i in ix)
            downs.extend(dict(fold=f,training_order=j,gene_id=ids[i],label=int(y[i]),seed=SEED) for j,i in enumerate(retained))
            for role,ix in [('outer_test',test),('inner_train_before_downsample',train),('inner_validation',val),('inner_train_retained',retained)]:
                counts.append(dict(fold=f,role=role,n_genes=len(ix),**{f'label_{c}':int((y[ix]==c).sum()) for c in range(3)}))
            tests.extend(test)
        assert sorted(tests)==list(range(len(y)))
        for name,data in [('outer_manifest',outer),('inner_manifest',inner),('downsampling_manifest',downs),('class_counts',counts)]:
            pd.DataFrame(data).to_csv(out/(name+'.tsv'),sep='\t',index=False)
        (out/'split_config.json').write_text(json.dumps({'scheme':'A','folds':k,'seed':SEED,
          'dataset_sha256':sha(ROOT/'01_processed'/key/'dataset.pt'),'inner_validation_fraction':0.2,
          'scaler_fit_scope':'retained_inner_train_valid_tokens','shared_bin_grouping':False},indent=2))
        rows.append(dict(celltype_id=key,status='ready',folds=k,n_genes=len(y)))
        if key=='liver_Hepatocytes':
            bdir=ROOT/'02_pilot/liver_Hepatocytes/split_comparison/scheme_B_legacy_original5fold/splits';bdir.mkdir(parents=True,exist_ok=True)
            retained=downsample(np.arange(len(y)),y);bk=min(5,int(np.bincount(y[retained],minlength=3).min()));assert bk>=3
            manifests=[]
            for f,(tr,te) in enumerate(StratifiedKFold(bk,shuffle=True,random_state=SEED).split(retained,y[retained]),1):
                for role,indices in [('train',retained[tr]),('heldout_earlystop_and_evaluation',retained[te])]:
                    manifests.extend(dict(fold=f,gene_id=ids[i],label=int(y[i]),role=role) for i in indices)
            pd.DataFrame(manifests).to_csv(bdir/'fold_manifest.tsv',sep='\t',index=False)
            pd.DataFrame({'order':range(len(retained)),'gene_id':ids[retained],'label':y[retained],'seed':SEED}).to_csv(bdir/'downsampling_manifest.tsv',sep='\t',index=False)
            (bdir/'split_config.json').write_text(json.dumps({'scheme':'B','folds':bk,'seed':SEED,
              'input_order':'gene_id lexicographic, matching legacy per-celltype sample order',
              'downsampling':'legacy Python random sample then shuffle; regenerated for V3 genes',
              'evaluation':'heldout also used for early stopping; not independent test'},indent=2))
        print('SPLITS',key,k,flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'00_common/split_readiness.tsv',sep='\t',index=False)

if __name__=='__main__':main()
