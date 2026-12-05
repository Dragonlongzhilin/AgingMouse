import gc
import pickle
from common import *

def run(root,cell,obj):
    frame=cohort(root,cell);base=root/'celltypes'/cell
    for fold in range(1,6):
        tr,te=indices(frame,fold);full=base/'full'/f'fold_{fold:02d}'
        with (full/'scaler.pkl').open('rb') as stream:scalers=pickle.load(stream)
        model=make_model(MARKS,42+fold-1);model.load_state_dict(torch.load(full/'best_model.pt',map_location='cpu',weights_only=True))
        dl=loader(obj,te,MARKS,scalers);criterion=torch.nn.CrossEntropyLoss(weight=core.compute_class_weights(obj['labels'][tr].numpy()))
        reference=pd.read_csv(full/'predictions.tsv.gz',sep='\t');check=evaluate(model,dl,criterion)
        assert reference.gene_id.tolist()==check['genes']
        error=float(np.max(np.abs(reference[PROBS].to_numpy()-check['probs'])));assert error<=1e-6
        for mark in MARKS:
            method='masking/'+mark;out=base/method;out.mkdir(parents=True,exist_ok=True);d=out/f'fold_{fold:02d}';d.mkdir(exist_ok=True)
            freeze(out/'config.json',dict(method=method,mask_location='before cross block: zero input, padding mask, present flag; block zeroes missing CLS/query/keys; aggregator zero weight',shared_configuration='manifest/execution.json'))
            freeze(d/'signature.json',fold_signature(root,cell,method,fold,MARKS,dict(checkpoint_sha256=sha(full/'best_model.pt'),unmasked_max_probability_error=error)))
            link(d/'config.json',out/'config.json')
            if (d/'metrics.json').exists():continue
            status(root,cell,method,fold=fold,state='inference')
            result=evaluate(model,dl,criterion,mask=mark);predictions(result,obj,te,fold,d/'predictions.tsv.gz');save(result['metrics'],d/'metrics.json')
        del model,dl;gc.collect()
