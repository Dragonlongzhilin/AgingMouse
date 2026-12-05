from pathlib import Path
from datetime import datetime
import json,os,platform
import numpy as np
import pandas as pd
import torch,sklearn
from initialize import ROOT,sha
from prepare_depth import MARKS
from dataset_io import EpiAgingDataset,rf_features,RF_FIELDS

def main():
    common=ROOT/'00_common';reg=pd.read_csv(common/'celltype_registry.tsv',sep='\t');summary=[]
    assert len(reg)==195 and reg.celltype_id.is_unique and reg.include.sum()==50
    assert set(reg.loc[reg.include,'celltype_id'])==set(pd.read_csv(common/'selected_celltypes_top50.tsv',sep='\t').celltype_id)
    assert len(reg[(reg.tissue_key=='skin')&reg.include])==3
    for row in pd.read_csv(common/'input_manifest.tsv',sep='\t').to_dict('records'):
        p=Path(row['path']);assert p.stat().st_size==row['size_bytes'] and sha(p)==row['sha256'],p
    for key in reg.loc[reg.include,'celltype_id']:
        out=ROOT/'01_processed'/key;ds=EpiAgingDataset(out/'dataset.pt');d=ds.data
        meta=pd.read_csv(out/'gene_metadata.tsv',sep='\t');assert len(meta)==len(ds)
        assert meta.gene_id.tolist()==d['gene_ids'] and np.array_equal(meta.label,d['labels'].numpy())
        assert d['feature_schema_sha256']==sha(common/'feature_schema.json')
        assert d['input_manifest_sha256']==sha(common/'input_manifest.tsv')
        assert d['marks']==MARKS and len(d['feature_names'])==5
        expected=np.where((meta.fdr<0.05)&(meta.logFC>0.3),1,np.where((meta.fdr<0.05)&(meta.logFC< -0.3),2,0))
        assert np.array_equal(expected,meta.label)
        for mark in MARKS:
            m=d['modalities'][mark];x=m['tokens'].numpy();v=m['valid_mask'].numpy();o=m['offsets'].numpy();present=m['modality_present'].numpy()
            assert x.ndim==2 and x.shape[1]==5 and x.dtype==np.float32 and np.isfinite(x).all()
            assert v.dtype==bool and present.dtype==bool and len(o)==len(ds)+1
            assert o[0]==0 and o[-1]==len(x) and np.all(np.diff(o)>=1) and np.all(np.diff(o)<=256)
            counts=np.add.reduceat(v.astype(int),o[:-1])
            assert np.array_equal(counts,meta[mark+'_n_valid_bins']) and np.array_equal(present,counts>0)
            assert np.all(x[~v]==0) and np.all(x[v,:2]>=0) and np.all((x[v,4]>=0)&(x[v,4]<=1))
            if mark in MARKS[3:]:assert np.all(x[v,4]>0)
            assert np.all(counts<=meta[mark+'_n_before_truncation'])
        rf,fields=rf_features(d);assert rf.shape==(len(ds),72) and len(fields)==72
        # Compare vectorized statistics against direct per-gene NumPy reductions.
        for i in sorted(set([0,len(ds)//2,len(ds)-1])):
            s=ds[i]
            for j,mark in enumerate(MARKS):
                m=s['modalities'][mark];x=m['tokens'][m['valid_mask']].numpy().astype(np.float64)
                if len(x):
                    a=x.mean(0);b=x.std(0);mx=x.max(0)
                    expected=[a[0],b[0],mx[0],a[1],b[1],mx[1],a[2],b[2],a[3],b[3],a[4],len(x)]
                else:expected=[0]*12
                assert np.allclose(rf[i,j*12:(j+1)*12],expected,rtol=1e-4,atol=2e-4)
        split=ROOT/'03_celltypes'/key/'scheme_A_optimized_outer5fold/splits'
        if (split/'outer_manifest.tsv').exists():
            outer=pd.read_csv(split/'outer_manifest.tsv',sep='\t');inner=pd.read_csv(split/'inner_manifest.tsv',sep='\t');down=pd.read_csv(split/'downsampling_manifest.tsv',sep='\t')
            tests=outer[outer.role=='test'];assert tests.gene_id.is_unique and set(tests.gene_id)==set(d['gene_ids'])
            for f in outer.fold.unique():
                test=set(outer[(outer.fold==f)&(outer.role=='test')].gene_id)
                train=set(inner[(inner.fold==f)&(inner.role=='train')].gene_id);val=set(inner[(inner.fold==f)&(inner.role=='validation')].gene_id)
                retained=set(down[down.fold==f].gene_id)
                assert not(test&train or test&val or train&val)
                assert test|train|val==set(d['gene_ids']) and retained<=train
            actual_folds=int(outer.fold.nunique())
        else:actual_folds=0
        r=json.loads((out/'dataset_qc/summary.json').read_text())
        assert r['dataset_sha256']==sha(out/'dataset.pt')
        summary.append(dict(celltype_id=key,n_genes=len(ds),n_unchanged=int((d['labels']==0).sum()),n_up=int((d['labels']==1).sum()),
          n_down=int((d['labels']==2).sum()),excluded_genes=r['n_unmapped_genes'],missing_rna_statistics=r['missing_rna_statistics'],
          actual_folds=actual_folds,dataset_bytes=r['dataset_bytes'],dataset_sha256=r['dataset_sha256']))
        print('VALIDATED',key,len(ds),actual_folds,flush=True)
    final=pd.DataFrame(summary);final.to_csv(common/'dataset_summary.tsv',sep='\t',index=False)
    code=Path(__file__).resolve().parent
    pd.DataFrame([dict(path=str(p),sha256=sha(p)) for p in code.iterdir() if p.is_file()]).to_csv(common/'code_manifest.tsv',sep='\t',index=False)
    report={'status':'passed','celltypes':len(final),'total_gene_celltype_records':int(final.n_genes.sum()),
      'datasets_bytes':int(final.dataset_bytes.sum()),'all_five_fold_ready':bool((final.actual_folds==5).all()),
      'total_excluded_gene_celltype_records':int(final.excluded_genes.sum()),
      'missing_rna_statistics':int(final.missing_rna_statistics.sum()),'validated_at':datetime.now().isoformat(),
      'checks':['source SHA-256 unchanged','fixed Top 50 and 3 Skin celltypes','gene/label/schema agreement',
        'finite five-dimensional tokens','offset/mask/missing consistency','10kb positive gene-body overlap',
        'RF 72D summaries agree with direct reductions','outer tests partition every gene exactly once','train/validation/test disjoint'],
      'environment':{'python':platform.python_version(),'torch':torch.__version__,'pandas':pd.__version__,'sklearn':sklearn.__version__}}
    (common/'data_preparation_validation.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
