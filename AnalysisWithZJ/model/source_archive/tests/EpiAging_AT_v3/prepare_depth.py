"""Freeze the source depth values and deterministic six-mark Top 50 ranking."""
import argparse
import hashlib
import json
import re
from pathlib import Path
import pandas as pd

MARKS = ['H3K27ac','H3K4me3','H3K4me1','H3K36me3','H3K27me3','H3K9me3']
TISSUES = {'Cerebellum':'braincb','Frontal cortex':'brainfc','Hippocampus':'brainhip',
           **{x:x.lower() for x in ['Heart','Liver','Lung','Kidney','BAT','Muscle','Spleen','Colon','Skin','Testis']}}

def normalized_cell(x):
    # Slashes in layer/subtype names are removed, matching the existing analysis keys.
    return re.sub(r'[\s-]+','_',str(x).strip().replace('/',''))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('xlsx');ap.add_argument('out');a=ap.parse_args()
    out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    d=pd.read_excel(a.xlsx)
    assert d.shape==(195,20),d.shape
    d.insert(0,'source_row',range(2,len(d)+2))
    d['tissue_original']=d.tissue;d['celltype_original']=d.cellType
    d['tissue_key']=d.tissue.map(TISSUES)
    assert d.tissue_key.notna().all()
    d['celltype']=d.cellType.map(normalized_cell)
    d['celltype_id']=d.tissue_key+'_'+d.celltype
    assert d.celltype_id.is_unique
    for m in MARKS:
        c=m+'.depth';d[c]=pd.to_numeric(d[c],errors='raise')
        assert d[c].notna().all() and (d[c]>=0).all()
    d.to_csv(out/'celltype_depth.tsv',sep='\t',index=False)
    for m in MARKS:d[m+'.depth_rank']=d[m+'.depth'].rank(method='dense',ascending=False).astype(int)
    rc=[m+'.depth_rank' for m in MARKS]
    d['mean_depth_rank']=d[rc].mean(axis=1);d['worst_depth_rank']=d[rc].max(axis=1)
    d=d.sort_values(['mean_depth_rank','worst_depth_rank','celltype_id'],kind='stable').reset_index(drop=True)
    d['overall_rank']=range(1,len(d)+1);d['selected_top50']=d.overall_rank<=50
    d.to_csv(out/'celltype_depth_rank.tsv',sep='\t',index=False)
    top=d.head(50);top.to_csv(out/'selected_celltypes_top50.tsv',sep='\t',index=False)
    assert 'liver_Hepatocytes' in set(top.celltype_id)
    assert set(top.loc[top.tissue_key=='skin','celltype'])=={'IFE_suprabasal','IFE_basal','Hair_follicle_stem_cells'}
    assert abs(d.iloc[49].mean_depth_rank-54.666666666666664)<1e-8
    report={'rows':len(d),'selected':len(top),'skin_total':int((d.tissue_key=='skin').sum()),
            'skin_selected':top.loc[top.tissue_key=='skin','celltype_id'].tolist(),
            'rank50':d.iloc[49][['celltype_id','mean_depth_rank']].to_dict(),
            'rank51':d.iloc[50][['celltype_id','mean_depth_rank']].to_dict(),
            'source_sha256':hashlib.sha256(Path(a.xlsx).read_bytes()).hexdigest()}
    (out/'depth_qc.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
