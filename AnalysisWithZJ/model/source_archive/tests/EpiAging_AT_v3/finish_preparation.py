from pathlib import Path
from datetime import datetime
import json,os,shutil
import numpy as np
import pandas as pd
import torch
from initialize import ROOT,sha
from dataset_io import rf_features,RF_FIELDS
from prepare_depth import MARKS

common=ROOT/'00_common';code=Path(__file__).resolve().parent
validation=json.loads((common/'data_preparation_validation.json').read_text())
assert validation['status']=='passed' and validation['celltypes']==50 and validation['all_five_fold_ready']
# Explicitly exercise absent and padded tokens independent of the real data coverage.
mock={'marks':['test'],'modalities':{'test':{
 'tokens':torch.tensor([[0.,0.,0.,0.,0.],[2.,4.,6.,8.,1.],[99.,99.,99.,99.,99.]]),
 'valid_mask':torch.tensor([False,True,False]),'offsets':torch.tensor([0,1,3]),'modality_present':torch.tensor([False,True])}}}
x,fields=rf_features(mock)
assert np.array_equal(x[0],np.zeros(12))
assert np.array_equal(x[1],np.array([2,0,2,4,0,4,6,0,8,0,1,1]))
bdir=ROOT/'02_pilot/liver_Hepatocytes/split_comparison/scheme_B_legacy_original5fold/splits'
b=pd.read_csv(bdir/'fold_manifest.tsv',sep='\t');keep=pd.read_csv(bdir/'downsampling_manifest.tsv',sep='\t')
held=b[b.role=='heldout_earlystop_and_evaluation']
assert held.gene_id.is_unique and set(held.gene_id)==set(keep.gene_id)
for f in b.fold.unique():
    fold=b[b.fold==f];tr=set(fold[fold.role=='train'].gene_id);te=set(fold[fold.role!='train'].gene_id)
    assert not tr&te and tr|te==set(keep.gene_id)
pilot=ROOT/'02_pilot/liver_Hepatocytes/split_comparison'
a=pilot/'scheme_A_optimized_outer5fold';a.mkdir(exist_ok=True)
target=ROOT/'03_celltypes/liver_Hepatocytes/scheme_A_optimized_outer5fold/splits'
if not (a/'splits').exists():os.symlink(os.path.relpath(target,a),a/'splits')
shutil.copy2(common/'default_config.yaml',pilot/'shared_model_config.yaml')
shutil.copy2(code/'README.md',ROOT/'README.md')
(common/'rf_feature_schema.json').write_text(json.dumps({'marks':MARKS,'per_mark_fields':RF_FIELDS,
 'full_dimensions':72,'single_modality_dimensions':12,'std_ddof':0,'missing_modality':'all 12 fields zero',
 'source':'unscaled valid tokens in dataset.pt','reader':str(code/'dataset_io.py')},indent=2))
pd.DataFrame([dict(path=str(p),sha256=sha(p)) for p in code.iterdir() if p.is_file()]).to_csv(common/'code_manifest.tsv',sep='\t',index=False)
rows=[]
for stage,p in [('input_freeze',common/'input_manifest.tsv'),('depth_top50',common/'depth_qc.json'),
 ('rna_export',common/'rna_registry.tsv'),('histone_export',common/'export_status.json'),
 ('dataset_build',common/'dataset_status.json'),('splits',common/'split_readiness.tsv'),
 ('independent_cpm_check',common/'independent_cpm_check.tsv'),('final_validation',common/'data_preparation_validation.json')]:
    rows.append(dict(stage=stage,status='completed',artifact=str(p),artifact_mtime=datetime.fromtimestamp(p.stat().st_mtime).astimezone().isoformat(),sha256=sha(p)))
pd.DataFrame(rows).to_csv(common/'run_registry.tsv',sep='\t',index=False)
genes=pd.read_csv(common/'dataset_summary.tsv',sep='\t')
counts=pd.concat([pd.read_csv(common/f'counts_qc_{m}.tsv',sep='\t') for m in MARKS],ignore_index=True)
counts.to_csv(common/'counts_qc_summary.tsv',sep='\t',index=False)
excluded=[]
for key in genes.celltype_id:
    f=ROOT/'01_processed'/key/'dataset_qc/excluded_genes.tsv';d=pd.read_csv(f,sep='\t');d['celltype_id']=key;excluded.append(d)
pd.concat(excluded,ignore_index=True).to_csv(common/'excluded_genes_all_celltypes.tsv',sep='\t',index=False)
report=f'''# EpiAging-AT V3 数据准备完成

服务器：10.28.0.127
输出：{ROOT}
完成时间：{datetime.now().astimezone().isoformat()}

- 固定 Top 50：50 个 cell types，包含 liver Hepatocytes 和 3 个 Skin cell types。
- 源输入：六个 counts、RNA RDS、GTF、深度 Excel；路径、mtime、SHA-256 已冻结。
- RNA 导出：50 份标签和 50 份表达表；histone 年龄平均 CPM：300 份 gzip TSV。
- dataset：50 份，共 {validation['total_gene_celltype_records']:,} 条 gene × cell type 记录；这里不是独立基因数。
- 数据集均为未缩放 5 维 tokens，packed storage，显式 valid_mask 和 modality_present。
- 方案 A：全部 50 个 cell types 的 5-fold manifests 已固定。
- liver 方案 B：旧顺序 downsampling + 5-fold 已准备，并验证 held-out 恰好覆盖保留 genes 一次。
- 所有源文件重新校验通过，实际 tokens、标签、mask、RF 72 维汇总和 train/validation/test 分离验收通过。
- 257 bins × 2 marks × 2 ages 的独立 CPM 检查通过；缺失/padding RF 统计的独立构造检查通过。

## 关键文件

- `00_common/dataset_summary.tsv`：各 cell type 的类别数、排除数、实际 folds、dataset 大小和校验值。
- `00_common/data_preparation_validation.json`：全量验收结果。
- `00_common/independent_cpm_check.tsv`：从原 counts 独立抽查结果。
- `00_common/excluded_genes_all_celltypes.tsv`：排除基因及原因。
- `00_common/celltype_registry.tsv`：全部 195 行、名称映射、RNA/六种 mark 样本数、Top 50 标记。
- `00_common/run_registry.tsv`、`input_manifest.tsv`、`code_manifest.tsv`：执行与来源记录。
- `01_processed/<celltype>/dataset.pt` 和 `gene_metadata.tsv`：训练直接数据及回溯表。
- `03_celltypes/<celltype>/scheme_A_optimized_outer5fold/splits/`：正式固定划分。
- `02_pilot/liver_Hepatocytes/split_comparison/`：A/B pilot 数据划分和共用配置。

## 下一步

实现/适配 V3 五维输入、packed reader 和 missing-modality mask 的训练脚本，先做 liver A/B pilot。当前未拟合 scaler，未训练或保存模型。每折 scaler 仅使用 retained inner-train 的有效 tokens。
用户已确认全部使用 CPU；继续使用现有 pytorch_env（PyTorch 2.12.0+cpu），device 固定为 cpu。先以单任务、8 个计算线程、1 个 inter-op 线程、2 个 DataLoader workers 运行短验证，再按实测吞吐调整。
'''
(ROOT/'DATA_PREPARATION_REPORT.md').write_text(report)
(common/'completion.json').write_text(json.dumps({'status':'complete','finished_at':datetime.now().isoformat(),
 'extra_checks':['scheme B partition','RF missing/padding excluded'],'report':str(ROOT/'DATA_PREPARATION_REPORT.md')},indent=2))
print(report)
