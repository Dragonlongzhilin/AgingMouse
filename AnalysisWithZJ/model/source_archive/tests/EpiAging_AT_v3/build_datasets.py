"""Build compact, unscaled per-celltype token datasets from the audited exports."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime
import gzip,hashlib,json,re,pickle,os
import numpy as np
import pandas as pd
import torch
from initialize import ROOT,sha
from prepare_depth import MARKS

COMMON=ROOT/'00_common'
FEATURES=['m3','m27','dist_to_tss_kb','rel_gene_start','overlap_gene']

def positions(start,end,tss,bs,be):
    center=(bs+be)/2.
    return np.column_stack(((center-tss)/1000.,(center-start)/(end-start),
        np.maximum(0,np.minimum(be,end)-np.maximum(bs,start))/(be-bs))).astype(np.float32)

def select_bins(start,end,tss,bs,be,flank=0,limit=256):
    left=np.searchsorted(be,max(0,start-flank),side='right')
    right=np.searchsorted(bs,end+flank,side='left')
    idx=np.arange(left,right,dtype=np.int64)
    center=(bs[idx]+be[idx])/2.
    order=np.lexsort((be[idx],bs[idx],np.abs(center-tss)))
    return idx[order[:limit]],len(idx)

def prepare_geometry():
    directory=COMMON/'geometry';directory.mkdir(exist_ok=True)
    top=pd.read_csv(COMMON/'selected_celltypes_top50.tsv',sep='\t')
    wanted=set()
    for key in top.celltype_id:
        wanted.update(pd.read_csv(COMMON/'export/rna_raw'/f'RNA_LABEL__{key}.tsv.gz',sep='\t',usecols=['gene_id']).gene_id)
    gtf=pd.read_csv(COMMON/'input_manifest.tsv',sep='\t').set_index('role').loc['GTF','path']
    rows=[]
    with open(gtf) as f:
        for line in f:
            if line.startswith('#'):continue
            cols=line.rstrip('\n').split('\t')
            if len(cols)!=9 or cols[2]!='gene':continue
            attr=dict(re.findall(r'(\w+) "([^"]*)"',cols[8]))
            ensembl=attr['gene_id'];symbol=attr.get('gene_name',ensembl)
            if symbol not in wanted:continue
            start=int(cols[3])-1;end=int(cols[4]);strand=cols[6]
            assert end>start and strand in ['+','-']
            rows.append(dict(gene_id=symbol,gtf_gene_id=ensembl,chrom=cols[0],start=start,end=end,
              strand=strand,tss=start if strand=='+' else end))
    allgenes=pd.DataFrame(rows)
    allgenes[allgenes.duplicated('gene_id',keep=False)].to_csv(directory/'duplicate_gene_symbols.tsv',sep='\t',index=False)
    genes=allgenes.drop_duplicates('gene_id',keep='first').set_index('gene_id')
    genes.to_csv(directory/'gene_annotation.tsv',sep='\t')
    geom={'genes':genes.to_dict('index'),'resolutions':{},'wanted_genes':len(wanted)}
    for res,marks,flank in [(1000,MARKS[:3],2000),(10000,MARKS[3:],0)]:
        reference=None;coord_hashes={}
        for mark in marks:
            arr=pd.read_csv(COMMON/'bin_coordinates'/f'{mark}.tsv.gz',sep='\t').feature_id.to_numpy()
            digest=hashlib.sha256(('\n'.join(arr)+'\n').encode()).hexdigest();coord_hashes[mark]=digest
            if reference is None:reference=arr
            else:assert np.array_equal(arr,reference),f'Coordinate mismatch: {mark}'
        parsed=pd.Series(reference).str.extract(r'^([^:]+):(\d+)-(\d+)$')
        assert not parsed.isna().any().any()
        chrom=parsed[0].to_numpy();bs=parsed[1].to_numpy(np.int64)-1;be=parsed[2].to_numpy(np.int64)
        assert np.all(be>bs) and np.all(bs>=0) and np.all((be-bs)<=res)
        bychrom={}
        for c in pd.unique(chrom):
            ii=np.flatnonzero(chrom==c)
            assert np.all(np.diff(bs[ii])>0) and np.all(be[ii][:-1]<=bs[ii][1:])
            bychrom[c]=(ii,bs[ii],be[ii])
        mapping={}
        for name,g in geom['genes'].items():
            if g['chrom'] not in bychrom:
                mapping[name]=(np.empty(0,dtype=np.int64),np.empty((0,3),dtype=np.float32),0);continue
            ii,bstart,bend=bychrom[g['chrom']]
            ix,before=select_bins(g['start'],g['end'],g['tss'],bstart,bend,flank)
            chosen=ii[ix]
            if len(chosen):
                assert np.all(be[chosen]>max(0,g['start']-flank)) and np.all(bs[chosen]<g['end']+flank)
            mapping[name]=(chosen,positions(g['start'],g['end'],g['tss'],bs[chosen],be[chosen]),before)
        geom['resolutions'][res]={'mapping':mapping,'feature_ids':reference,'coordinate_hashes':coord_hashes}
    with (directory/'geometry.pkl').open('wb') as f:pickle.dump(geom,f,protocol=5)
    (directory/'geometry_qc.json').write_text(json.dumps({'rna_union_genes':len(wanted),'mapped_gene_symbols':len(genes),
      'duplicated_symbol_rows':int(allgenes.duplicated('gene_id',keep=False).sum()),
      'coordinate_hashes':{str(r):v['coordinate_hashes'] for r,v in geom['resolutions'].items()}},indent=2))
    print('Geometry ready:',len(genes),'gene symbols',flush=True)

def build_registry():
    depth=pd.read_csv(COMMON/'celltype_depth_rank.tsv',sep='\t')
    rna=pd.read_csv(COMMON/'rna_registry.tsv',sep='\t')
    assert set(depth.celltype_id)==set(rna.celltype_id)
    reg=depth.merge(rna,on='celltype_id',validate='one_to_one')
    for mark in MARKS:
        meta=pd.read_csv(COMMON/f'samples_{mark}.tsv',sep='\t')
        counts=meta.groupby(['celltype_id','age']).size().unstack(fill_value=0).reindex(columns=['Young','Old'],fill_value=0)
        for age in ['Young','Old']:reg[f'{mark}_n_{age}']=reg.celltype_id.map(counts[age]).fillna(0).astype(int)
        reg[f'{mark}_present']=(reg[f'{mark}_n_Young']>0)&(reg[f'{mark}_n_Old']>0)
        reg[f'{mark}_sample_count']=reg[f'{mark}_n_Young']+reg[f'{mark}_n_Old']
    reg['n_present_marks']=reg[[m+'_present' for m in MARKS]].sum(axis=1)
    reg['include']=reg.selected_top50 & reg.RNA_present & (reg.RNA_n_Young>0)&(reg.RNA_n_Old>0)&(reg.n_present_marks>0)
    reg['exclude_reason']=np.where(~reg.selected_top50,'outside_fixed_top50',np.where(reg.include,'','missing_RNA_age_or_all_marks'))
    reg.to_csv(COMMON/'celltype_registry.tsv',sep='\t',index=False)
    assert reg.include.sum()==50,'Top 50 has unusable source inputs; do not replace with lower-ranked celltypes'
    return reg

_G=None
def initialize_worker():
    global _G
    torch.set_num_threads(1)
    with (COMMON/'geometry/geometry.pkl').open('rb') as f:_G=pickle.load(f)

def build_one(row):
    key=row['celltype_id'];out=ROOT/'01_processed'/key;qc=out/'dataset_qc'
    qc.mkdir(parents=True,exist_ok=True)
    if (out/'dataset.pt').exists():raise RuntimeError('Dataset exists: '+key)
    labels_path=COMMON/'export/rna_raw'/f'RNA_LABEL__{key}.tsv.gz'
    labels=pd.read_csv(labels_path,sep='\t').sort_values('gene_id',kind='stable').reset_index(drop=True)
    assert labels.gene_id.is_unique
    excluded=labels[~labels.gene_id.isin(_G['genes'])].copy();excluded['reason']='no_gene_symbol_in_GTF'
    labels=labels[labels.gene_id.isin(_G['genes'])].reset_index(drop=True)
    usable=labels.gene_id.map(lambda name:any(row[m+'_present'] and len(_G['resolutions'][1000 if m in MARKS[:3] else 10000]['mapping'][name][0])>0 for m in MARKS))
    no_bins=labels[~usable].copy();no_bins['reason']='no_bins_in_any_available_modality'
    excluded=pd.concat([excluded,no_bins],ignore_index=True)
    excluded.to_csv(qc/'excluded_genes.tsv',sep='\t',index=False)
    labels=labels[usable].reset_index(drop=True)
    names=labels.gene_id.tolist();n=len(names);assert n>0
    metadata=labels.copy();metadata['tissue']=row['tissue_key'];metadata['celltype']=row['celltype'];metadata['celltype_id']=key
    for k in ['gtf_gene_id','chrom','start','end','strand','tss']:metadata[k]=[ _G['genes'][name][k] for name in names]
    modalities={};source_rows=[dict(role='RNA_labels',path=str(labels_path),sha256=sha(labels_path))]
    modqc=[]
    for mark in MARKS:
        res=1000 if mark in MARKS[:3] else 10000;geo=_G['resolutions'][res]
        path=COMMON/'export/histone_raw'/f'{mark}__{key}.tsv.gz'
        if row[mark+'_present']:
            raw=pd.read_csv(path,sep='\t',dtype={'m3':np.float32,'m27':np.float32})
            assert np.array_equal(raw.feature_id.to_numpy(),geo['feature_ids'])
            signal=raw[['m3','m27']].to_numpy()
            assert np.isfinite(signal).all() and (signal>=0).all()
            source_rows.append(dict(role=mark,path=str(path),sha256=sha(path)))
        else:signal=None
        chunks=[];masks=[];offsets=[0];present=[];before_counts=[];valid_counts=[]
        for name in names:
            idx,pos,before=geo['mapping'][name]
            before_counts.append(before)
            if signal is None or len(idx)==0:
                x=np.zeros((1,5),np.float32);mask=np.zeros(1,bool);present.append(False);valid_counts.append(0)
            else:
                x=np.column_stack((signal[idx],pos)).astype(np.float32);mask=np.ones(len(x),bool);present.append(True);valid_counts.append(len(x))
                assert len(x)<=256 and np.isfinite(x).all()
                if res==10000:assert (x[:,4]>0).all()
            chunks.append(x);masks.append(mask);offsets.append(offsets[-1]+len(x))
        values=np.concatenate(chunks);vm=np.concatenate(masks);pres=np.array(present,bool)
        modalities[mark]={'tokens':torch.from_numpy(values),'valid_mask':torch.from_numpy(vm),
          'offsets':torch.tensor(offsets,dtype=torch.int64),'modality_present':torch.from_numpy(pres)}
        metadata[mark+'_n_before_truncation']=before_counts;metadata[mark+'_n_valid_bins']=valid_counts
        metadata[mark+'_missing']=~pres
        modqc.append(dict(mark=mark,n_genes=n,valid_tokens=int(vm.sum()),missing_genes=int((~pres).sum()),
          truncated_genes=int((np.array(before_counts)>256).sum()),max_tokens=max(valid_counts),
          median_tokens=float(np.median(valid_counts)),p95_tokens=float(np.percentile(valid_counts,95))))
        del chunks,masks,signal
    assert np.stack([m['modality_present'].numpy() for m in modalities.values()]).any(axis=0).all(),'Gene has no usable marks'
    dataset={'format_version':3,'storage_layout':'packed_ragged','celltype_id':key,'tissue':row['tissue_key'],
      'celltype':row['celltype'],'gene_ids':names,'labels':torch.tensor(labels.label.to_numpy(),dtype=torch.int64),
      'label_names':labels.type.tolist(),'marks':MARKS,'feature_names':FEATURES,'modalities':modalities,
      'feature_schema_sha256':sha(COMMON/'feature_schema.json'),'input_manifest_sha256':sha(COMMON/'input_manifest.tsv'),
      'source_exports':source_rows}
    temp=out/'dataset.pt.tmp';torch.save(dataset,temp);temp.replace(out/'dataset.pt')
    metadata.to_csv(out/'gene_metadata.tsv',sep='\t',index=False)
    pd.DataFrame(modqc).to_csv(qc/'modality_qc.tsv',sep='\t',index=False)
    pd.DataFrame(source_rows).to_csv(qc/'source_manifest.tsv',sep='\t',index=False)
    counts=labels.type.value_counts().to_dict()
    report=dict(celltype_id=key,n_genes=n,n_unmapped_genes=len(excluded),class_counts=counts,
      missing_rna_statistics=int(labels.missing_rna_stat.sum()),dataset_bytes=(out/'dataset.pt').stat().st_size,
      dataset_sha256=sha(out/'dataset.pt'),finished_at=datetime.now().isoformat())
    (qc/'summary.json').write_text(json.dumps(report,indent=2))
    return report

def main():
    reg=build_registry();prepare_geometry()
    top=reg[reg.include].copy();top['pilot_first']=top.celltype_id!='liver_Hepatocytes';top=top.sort_values(['pilot_first','overall_rank'])
    status={'status':'running','completed':[],'errors':[],'started_at':datetime.now().isoformat()}
    def save():(COMMON/'dataset_status.json').write_text(json.dumps(status,indent=2))
    save()
    with ProcessPoolExecutor(max_workers=2,initializer=initialize_worker) as pool:
        futures={pool.submit(build_one,row):row['celltype_id'] for row in top.to_dict('records')}
        for f in as_completed(futures):
            try:
                r=f.result();status['completed'].append(r);print('DONE',r['celltype_id'],r['n_genes'],r['class_counts'],flush=True)
            except Exception as e:status['errors'].append({'celltype_id':futures[f],'error':repr(e)});print('ERROR',futures[f],repr(e),flush=True)
            save()
    status['status']='completed' if len(status['completed'])==50 and not status['errors'] else 'failed'
    status['finished_at']=datetime.now().isoformat();save()
    if status['status']!='completed':raise RuntimeError('Dataset build incomplete')

if __name__=='__main__':main()
