import json,hashlib,os,shutil,platform
from pathlib import Path
from datetime import datetime
import pandas as pd
import yaml
from prepare_depth import MARKS

ROOT=Path('/storage/zhangyanxiaoLab/suzhuojie/projects/pairtag_model/output/EpiAging_AT_v3_dual5fold')
BASE=Path('/storage/zhangyanxiaoLab/longzhilin/Projects/AgingMouse/PairedTag')
CODE=Path(__file__).resolve().parent
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
    return h.hexdigest()

def main():
    common=ROOT/'00_common';common.mkdir(parents=True,exist_ok=True)
    for name in ['01_processed','02_pilot','03_celltypes','04_cross_celltype_summary']:(ROOT/name).mkdir(exist_ok=True)
    for p in (CODE/'prepared_common').iterdir():shutil.copy2(p,common/p.name)
    inputs=[]
    for m in MARKS:
        resolution='bin1kb' if m in MARKS[:3] else 'bin10kb'
        inputs.append((m+'_counts',BASE/'3.histoneLevel'/m/resolution/'differentialBinAnalysis/counts.rds'))
    inputs += [('RNA',BASE/'2.rnaLevel/differentialGeneAnalysis/RNA.edgeR.list.rds'),
      ('GTF',Path('/storage/zhangyanxiaoLab/xiongxiong/Reference/Annotation/mm10.gencode.annotation.gtf')),
      ('celltype_depth',Path('/storage/zhangyanxiaoLab/suzhuojie/projects/pairedtag_27ac_4me1/data/PT.info.cellType.xlsx'))]
    rows=[]
    for role,p in inputs:
        s=p.stat();digest=sha(p)
        rows.append(dict(role=role,path=str(p),realpath=str(p.resolve()),size_bytes=s.st_size,
          mtime_ns=s.st_mtime_ns,mtime=datetime.fromtimestamp(s.st_mtime).astimezone().isoformat(),sha256=digest))
        print('Input verified',role,s.st_size,flush=True)
    pd.DataFrame(rows).to_csv(common/'input_manifest.tsv',sep='\t',index=False)
    assert rows[-1]['sha256']==json.loads((common/'depth_qc.json').read_text())['source_sha256']
    schema={'version':'EpiAging_AT_v3_dual5fold','marks':MARKS,'input_dim':5,
      'features':['m3','m27','dist_to_tss_kb','rel_gene_start','overlap_gene'],
      'dtype':'float32','labels':{'unchanged':0,'up':1,'down':2},
      'coordinates':'0-based half-open; counts feature_id is 1-based inclusive and is converted once',
      'tss':'plus=start; minus=end (legacy boundary convention)',
      'dist_to_tss_kb':'(bin_center-tss)/1000; genomic signed, no strand multiplier',
      'rel_gene_start':'(bin_center-gene_start)/(gene_end-gene_start)',
      'overlap_gene':'intersection_length(bin,gene_body)/bin_width',
      'sort':['abs(dist_to_tss_kb)','chrom','start','end'],'max_tokens':256,
      'valid_mask':'true for actual finite bins, including zero-count bins; false for missing placeholder/padding',
      'missing':'one zero token with valid_mask=False and modality_present=False',
      'cpm':'per-column counts / sum(all bins in that column) * 1e6; arithmetic mean of per-sample CPM within age across assays',
      'gene_id':'RNA row key (gene symbol); gtf_gene_id retained separately',
      'duplicate_gene_symbols':'retain first gene record in source GTF order, as legacy; record alternatives',
      'gene_inclusion':'all RNA-labelled genes mapped to GTF with at least one usable modality; exclusions recorded; no cross-celltype frequency or DEG-score filtering',
      'scaling':'none in dataset; fit using downsampled inner-train valid tokens only during training',
      'export_format':'gzip TSV, histone rows contain feature_id,m3,m27; per-sample provenance/library sizes in samples_<mark>.tsv',
      'storage_layout':{'layout':'packed_ragged','gene_ids':'list[str]','labels':'int64 tensor [n_gene]',
        'modalities':'per mark: tokens [sum_lengths,5], valid_mask [sum_lengths], offsets [n_gene+1], modality_present [n_gene]',
        'reader':'code/EpiAging_AT_v3/dataset_io.py:EpiAgingDataset'}}
    (common/'feature_schema.json').write_text(json.dumps(schema,indent=2))
    config={'output_root':str(ROOT),'marks':MARKS,'input_dim':5,'max_tokens_per_mark':256,
      'label_rule':{'fdr_lt':0.05,'logfc_up_gt':0.3,'logfc_down_lt':-0.3,'missing_statistics':'unchanged, matching legacy; flagged'},
      'model':{'d_model':128,'nhead':4,'num_layers':2,'ff_dim':256,'dropout':0.1,'mlp_hidden':128,'num_classes':3},
      'training':{'batch_size':64,'epochs':40,'lr':0.0001,'weight_decay':0.0001,'patience':6,
        'optimizer':'AdamW','loss':'class-weighted CrossEntropyLoss','best_metric':'macro_f1','seeds':[42]},
      'splits':{'outer_folds':5,'inner_validation_fraction':0.2,'seed':42,'minimum_folds':3,'shared_bin_grouping':False},
      'downsampling':{'unchanged_keep':'min(int(round(0.5*(n_up+n_down))), n_unchanged)','rng':'random.Random(42)','retain_all_up_down':True},
      'execution':{'stage':'data_preparation_only','device':'cpu','torch_num_threads':8,'torch_num_interop_threads':1,'dataloader_num_workers':2,'max_parallel_training_jobs':1,'python':os.sys.executable,'LD_LIBRARY_PATH':os.environ.get('LD_LIBRARY_PATH','')}}
    (common/'default_config.yaml').write_text(yaml.safe_dump(config,sort_keys=False))
    pd.DataFrame([dict(mark=m,resolution_bp=1000 if m in MARKS[:3] else 10000,
      flank_bp=2000 if m in MARKS[:3] else 0,mark_order=i) for i,m in enumerate(MARKS)]).to_csv(common/'mark_registry.tsv',sep='\t',index=False)
    pd.DataFrame([dict(path=str(p),sha256=sha(p)) for p in CODE.glob('*') if p.is_file()]).to_csv(common/'code_manifest.tsv',sep='\t',index=False)
    (common/'environment_initial.json').write_text(json.dumps({'python':platform.python_version(),'platform':platform.platform(),'executable':os.sys.executable},indent=2))

if __name__=='__main__':main()
