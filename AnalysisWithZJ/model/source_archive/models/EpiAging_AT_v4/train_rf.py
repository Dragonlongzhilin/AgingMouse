import joblib
from sklearn.ensemble import RandomForestClassifier
from vendor.dataset_io import rf_features
from common import *

def run(root,cell,obj):
    frame=cohort(root,cell);out=root/'celltypes'/cell/'rf_full';out.mkdir(parents=True,exist_ok=True)
    x,names=rf_features(obj);assert x.shape==(len(obj['gene_ids']),72)
    names=[n.replace('__m3_','__log1p_m3_').replace('__m27_','__log1p_m27_') for n in names]
    freeze(out/'config.json',dict(parameters=RF_PARAMS,feature_names=names,preprocessing='per-bin log1p before statistics; ddof0; no z-score',protocol='dev_reused_holdout',shared_configuration='manifest/execution.json'))
    for fold in range(1,6):
        d=out/f'fold_{fold:02d}';d.mkdir(exist_ok=True)
        freeze(d/'signature.json',dict(execution_sha256=sha(root/'manifest/execution.json'),cohort_sha256=sha(root/'cohorts'/cell/'cohort.tsv'),fold=fold,random_state=42+fold-1))
        link(d/'config.json',out/'config.json')
        if (d/'metrics.json').exists():continue
        tr,te=indices(frame,fold);status(root,cell,'rf_full',fold=fold,state='training')
        model=RandomForestClassifier(**RF_PARAMS,random_state=42+fold-1);model.fit(x[tr],obj['labels'][tr].numpy());assert list(model.classes_)==[0,1,2]
        p=model.predict_proba(x[te]);joblib.dump(model,d/'model.joblib',compress=3)
        predictions(dict(probs=p,genes=[obj['gene_ids'][i] for i in te]),obj,te,fold,d/'predictions.tsv.gz')
        save(core.evaluate_predictions(obj['labels'][te].numpy(),p.argmax(1),p),d/'metrics.json')
    status(root,cell,'rf_full',state='completed')
