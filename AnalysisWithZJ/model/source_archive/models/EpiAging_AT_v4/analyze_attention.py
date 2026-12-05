import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *

def run(root,cell):
    base=root/'celltypes'/cell;out=base/'attention';out.mkdir(exist_ok=True)
    groups=[];cross_groups=[];all_ids=[]
    for fold in range(1,6):
        d=base/'full'/f'fold_{fold:02d}';a=np.load(d/'attention.npz');p=pd.read_csv(d/'predictions.tsv.gz',sep='\t')
        assert a['gene_ids'].tolist()==p.gene_id.tolist() and a['marks'].tolist()==MARKS
        assert a['cross'].shape==(len(p),4,6,6) and a['aggregation'].shape==(len(p),6)
        assert np.isfinite(a['cross']).all() and np.isfinite(a['aggregation']).all()
        assert np.allclose(a['cross'].sum(-1),a['present'][:,None,:],atol=1e-6)
        assert np.allclose(a['aggregation'].sum(1),a['present'].any(1),atol=1e-6)
        all_ids+=p.gene_id.tolist()
        for grouping,value,mask in [('overall','all',np.ones(len(p),bool))]+[('true_label',str(c),(p.true_label==c).to_numpy()) for c in range(3)]+[('correct',str(v),((p.true_label==p.pred_label)==v).to_numpy()) for v in [True,False]]:
            for j,m in enumerate(MARKS):
                v=a['aggregation'][mask,j]
                groups.append(dict(fold=fold,group=grouping,value=value,mark=m,n_genes=len(v),mean=float(v.mean()) if len(v) else None,std=float(v.std()) if len(v) else None))
            for h in range(4):
                for q,qm in enumerate(MARKS):
                    for k,km in enumerate(MARKS):
                        v=a['cross'][mask,h,q,k]
                        cross_groups.append(dict(fold=fold,group=grouping,value=value,head=h,query_mark=qm,key_mark=km,n_genes=len(v),mean=float(v.mean()) if len(v) else None))
    assert len(all_ids)==len(set(all_ids))==len(cohort(root,cell))
    # Raw arrays stay in full/fold_XX/attention.npz; index rather than a duplicate merged binary.
    freeze(out/'raw_index.json',dict(files=[f'../full/fold_{f:02d}/attention.npz' for f in range(1,6)],aggregation_axes=['gene','mark'],cross_axes=['gene','head','query_mark','key_mark'],interpretation='descriptive attention, not causal contribution'))
    g=pd.DataFrame(groups);c=pd.DataFrame(cross_groups)
    for frame,keys in [(g,['group','value','mark']),(c,['group','value','head','query_mark','key_mark'])]:
        pooled=[]
        for key,sub in frame.groupby(keys):
            n=int(sub.n_genes.sum());row=dict(zip(keys,key));row.update(fold=0,n_genes=n,mean=float((sub['mean'].fillna(0)*sub.n_genes).sum()/n) if n else None)
            if 'std' in sub:
                second=((sub['std'].fillna(0)**2+sub['mean'].fillna(0)**2)*sub.n_genes).sum()/n if n else 0
                row['std']=float(np.sqrt(max(0,second-row['mean']**2))) if n else None
            pooled.append(row)
        frame_out=pd.concat([frame,pd.DataFrame(pooled)],ignore_index=True)
        write_tsv(frame_out,out/('aggregation_summary.tsv' if frame is g else 'cross_summary.tsv.gz'))
    pooled=pd.read_csv(out/'aggregation_summary.tsv',sep='\t');sub=pooled[(pooled.fold==0)&(pooled.group=='true_label')]
    matrix=sub.pivot(index='value',columns='mark',values='mean').reindex(index=['0','1','2'],columns=MARKS)
    # pandas may infer mixed value column as strings; enforce stable class labels above.
    cm=c[c.group=='overall'].groupby(['query_mark','key_mark'])[['mean','n_genes']].apply(lambda z:np.average(z['mean'],weights=z.n_genes)).unstack().reindex(index=MARKS,columns=MARKS)
    fig,axes=plt.subplots(1,2,figsize=(14,4.8),constrained_layout=True)
    for ax,data,title,ys in [(axes[0],matrix,'Aggregation by true class',core.LABEL_NAMES),(axes[1],cm,'Cross attention: mean across heads',MARKS)]:
        im=ax.imshow(data.astype(float),cmap='Blues',vmin=0,vmax=1);ax.set_xticks(range(6),MARKS,rotation=45,ha='right');ax.set_yticks(range(len(ys)),ys);ax.set_title(title);fig.colorbar(im,ax=ax,shrink=.65)
    fig.suptitle(cell+' | Descriptive weights; not causal importance');fig.savefig(out/'attention_summary.png',dpi=180);plt.close(fig)
