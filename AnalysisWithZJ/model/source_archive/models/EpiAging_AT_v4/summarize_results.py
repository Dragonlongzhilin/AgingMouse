import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from common import *

def read_method(base,method):
    return pd.concat([pd.read_csv(base/method/f'fold_{f:02d}'/'predictions.tsv.gz',sep='\t') for f in range(1,6)],ignore_index=True)

def run(root,cell,partial=False):
    base=root/'celltypes'/cell;out=base/'comparison';out.mkdir(exist_ok=True)
    expected=cohort(root,cell).set_index('gene_id');rows=[];contributions=[];changes=[];frames={};fold_rows=[];pooled_confusion={}
    for method in all_methods():
        if not all((base/method/f'fold_{f:02d}'/'metrics.json').exists() for f in range(1,6)):
            if partial:continue
            raise AssertionError('Incomplete method '+method)
        p=read_method(base,method);assert p.gene_id.is_unique and set(p.gene_id)==set(expected.index)
        assert np.array_equal(p.true_label,expected.loc[p.gene_id,'label']) and np.array_equal(p.fold,expected.loc[p.gene_id,'fold'])
        probs=p[PROBS].to_numpy();assert np.isfinite(probs).all() and np.all(probs>=0) and np.allclose(probs.sum(1),1,atol=1e-6)
        assert np.array_equal(p.pred_label,probs.argmax(1))
        metrics=core.evaluate_predictions(p.true_label.to_numpy(),p.pred_label.to_numpy(),probs)
        rows.append(dict(method=method,**{k:v for k,v in metrics.items() if k!='confusion_matrix'}));frames[method]=p.set_index('gene_id')
        pooled_confusion[method]=metrics['confusion_matrix']
        for fold,sub in p.groupby('fold'):
            m=core.evaluate_predictions(sub.true_label.to_numpy(),sub.pred_label.to_numpy(),sub[PROBS].to_numpy())
            saved=json.loads((base/method/f'fold_{fold:02d}'/'metrics.json').read_text())
            for key,value in m.items():
                if key=='confusion_matrix':assert value==saved[key]
                elif value is not None:assert abs(value-saved[key])<1e-10,(method,fold,key)
            if method=='full' or method.startswith(('single/','lomo/')):
                h=pd.read_csv(base/method/f'fold_{fold:02d}'/'history.tsv',sep='\t')
                assert saved['best_epoch']==int(h.loc[h.val_macro_f1.idxmax(),'epoch'])
            fold_rows.append(dict(method=method,fold=int(fold),**{k:v for k,v in m.items() if k!='confusion_matrix'}))
    save(dict(labels=core.LABEL_NAMES,matrices=pooled_confusion),out/'pooled_confusion_matrices.json')
    table=pd.DataFrame(rows);write_tsv(table,out/'method_comparison.tsv');write_tsv(pd.DataFrame(fold_rows),out/'fold_metrics.tsv')
    if 'full' in frames:
        f=frames['full'];fm=table.set_index('method').loc['full']
        for method,p in frames.items():
            if method=='full':continue
            p=p.loc[f.index];correct_full=(f.true_label==f.pred_label);correct_variant=(p.true_label==p.pred_label)
            lost=correct_full&~correct_variant;gained=~correct_full&correct_variant
            if method.startswith(('lomo/','masking/')):
                vm=table.set_index('method').loc[method]
                contributions.append(dict(method=method,full_minus_variant_acc=float(fm.acc-vm.acc),full_minus_variant_macro_f1=float(fm.macro_f1-vm.macro_f1),full_minus_variant_balanced_acc=float(fm.balanced_acc-vm.balanced_acc),lost_correct=int(lost.sum()),gained_correct=int(gained.sum()),net_full_advantage=int(lost.sum()-gained.sum())))
            for kind,mask in [('full_correct_variant_wrong',lost),('full_wrong_variant_correct',gained)]:
                s=f.loc[mask,['true_label','pred_label','fold']].rename(columns={'pred_label':'full_prediction'}).copy();s['variant_prediction']=p.loc[mask,'pred_label'];s['method']=method;s['change']=kind;changes.append(s.reset_index())
        write_tsv(pd.DataFrame(contributions),out/'paired_contributions.tsv')
        if changes:write_tsv(pd.concat(changes,ignore_index=True),out/'gene_changes.tsv.gz')
    if not partial:
        assert len(table)==20
        fig,axes=plt.subplots(1,2,figsize=(13,7.8),constrained_layout=True)
        labels=table.method.str.replace('single/','Single ',regex=False).str.replace('lomo/','LOMO ',regex=False).str.replace('masking/','Mask ',regex=False)
        axes[0].barh(labels,table.acc*100);axes[0].invert_yaxis();axes[0].set_xlabel('Development accuracy (%)');axes[0].set_title('20 prediction conditions')
        ct=pd.DataFrame(contributions)
        for prefix,color in [('lomo/','steelblue'),('masking/','darkorange')]:
            sub=ct[ct.method.str.startswith(prefix)];offset=-.18 if prefix=='lomo/' else .18
            axes[1].barh(np.arange(6)+offset,sub.full_minus_variant_acc*100,height=.34,label=prefix[:-1],color=color)
        axes[1].set_yticks(range(6),MARKS);axes[1].invert_yaxis();axes[1].axvline(0,color='black',lw=.8);axes[1].set_xlabel('Full − variant accuracy (percentage points)');axes[1].legend();axes[1].set_title('Paired modality contributions')
        fig.suptitle(cell+' | Reused heldout development evaluation');fig.savefig(out/'performance_summary.png',dpi=180);plt.close(fig)
    report=f'# {cell} V4 分析'+('（进行中）' if partial else '（完成）')+'\n\n'
    report+='评估：五折 dev_reused_holdout；heldout 同时用于 Macro-F1 选模与报分。存在反复开发选择偏差，成绩仅代表 RNA 统计筛选后的队列；不能视为独立测试或跨区域泛化性能。\n\n'
    report+=f'共 {len(expected)} 个基因；已完成 {len(table)}/20 个预测条件。Attention 是描述性分析，不计作额外模型，也不代表因果贡献。\n\n'
    report+='| 条件 | Accuracy | Macro-F1 | Balanced accuracy |\n|---|---:|---:|---:|\n'
    for r in table.itertuples():report+=f'| {r.method} | {r.acc*100:.4f}% | {r.macro_f1:.6f} | {r.balanced_acc:.6f} |\n'
    report+='\n输出审阅：本报告与 method_comparison.tsv 是同一结果的人类阅读/机器读取形式。每折预测只存一份，没有额外 OOF 复制；原始 attention 只存 full/fold_XX/attention.npz，attention/raw_index.json 指向来源。配置与 scaler 使用相对链接共享，保留每折入口。best_model 用于推理，last_checkpoint 含优化器与随机状态用于续跑，二者用途不同。未复制原始 dataset。\n\n'
    report+='核心查看：performance_summary.png、method_comparison.tsv、paired_contributions.tsv、gene_changes.tsv.gz、../attention/attention_summary.png。分类别指标在比较表与各折 metrics.json；混淆矩阵在 pooled_confusion_matrices.json 与各折 metrics.json。\n'
    (out/'REPORT.md').write_text(report)
    if not partial:
        save(dict(status='passed',validated_at=now(),n_genes=len(expected),methods=20,training_folds=70,masking_evaluations=30,genes_labels_folds_probabilities_metrics_selection_paired_changes_verified=True,files={str(p.relative_to(root)):sha(p) for p in sorted(base.rglob('*')) if p.is_file() and not p.is_symlink() and p.name!='validation.json'}),out/'validation.json')
