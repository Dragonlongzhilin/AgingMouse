import gc
import pickle
import random
import time
import numpy as np
import torch
from common import *

def run(root,cell,obj,method,folds=(1,2,3,4,5),epochs=40):
    frame=cohort(root,cell); marks=mark_list(method); out=root/'celltypes'/cell/method;out.mkdir(parents=True,exist_ok=True)
    freeze(out/'config.json',dict(shared_configuration='manifest/execution.json',method=method,marks=marks,model=CFG,protocol='dev_reused_holdout'))
    for fold in folds:
        d=out/f'fold_{fold:02d}';d.mkdir(exist_ok=True)
        freeze(d/'signature.json',fold_signature(root,cell,method,fold,marks))
        link(d/'config.json',out/'config.json');link(d/'scaler.pkl',root/'splits'/cell/f'fold_{fold:02d}'/'scaler.pkl')
        if (d/'metrics.json').exists(): continue
        tr,te=indices(frame,fold)
        with (d/'scaler.pkl').open('rb') as stream: all_scalers=pickle.load(stream)
        scalers={m:all_scalers[m] for m in marks}
        seed=42+fold-1;model=make_model(marks,seed)
        weights=core.compute_class_weights(obj['labels'][tr].numpy()); criterion=torch.nn.CrossEntropyLoss(weight=weights)
        opt=torch.optim.AdamW(model.parameters(),lr=1e-4,weight_decay=1e-4)
        gen=torch.Generator().manual_seed(seed)
        train_dl=loader(obj,tr,marks,scalers,True,gen); val_dl=loader(obj,te,marks,scalers)
        history=[];best=-1.;best_epoch=0;patience=0;start=1
        last=d/'last_checkpoint.pt'
        if last.exists():
            checkpoint=torch.load(last,map_location='cpu',weights_only=False)
            assert checkpoint['signature']==json.loads((d/'signature.json').read_text())
            model.load_state_dict(checkpoint['model']);opt.load_state_dict(checkpoint['optimizer'])
            history=checkpoint['history'];best=checkpoint['best'];best_epoch=checkpoint['best_epoch'];patience=checkpoint['patience'];start=checkpoint['epoch']+1
            random.setstate(checkpoint['random']);np.random.set_state(checkpoint['numpy']);torch.set_rng_state(checkpoint['torch']);gen.set_state(checkpoint['loader'])
        for epoch in range(start,epochs+1):
            if patience>=6: break
            started=time.monotonic();status(root,cell,method,fold=fold,epoch=epoch,completed_epochs=len(history),best_epoch=best_epoch,state='training')
            model.train();loss_sum=weight_sum=0.
            for b in train_dl:
                opt.zero_grad(set_to_none=True);result=model(b['modalities']);loss=criterion(result['logits'],b['label'])
                assert torch.isfinite(loss);loss.backward();opt.step()
                w=float(weights[b['label']].sum()); loss_sum+=float(loss.detach())*w;weight_sum+=w
            val=evaluate(model,val_dl,criterion)['metrics']
            row=dict(epoch=epoch,train_loss=loss_sum/weight_sum,val_loss=val['loss'],val_acc=val['acc'],val_macro_f1=val['macro_f1'],val_balanced_acc=val['balanced_acc'],seconds=time.monotonic()-started)
            history.append(row)
            if val['macro_f1']>best:
                best=val['macro_f1'];best_epoch=epoch;patience=0;core.save_checkpoint(model.state_dict(),d/'best_model.pt')
            else: patience+=1
            write_tsv(pd.DataFrame(history),d/'history.tsv')
            core.save_checkpoint(dict(signature=json.loads((d/'signature.json').read_text()),model=model.state_dict(),optimizer=opt.state_dict(),history=history,best=best,best_epoch=best_epoch,patience=patience,epoch=epoch,random=random.getstate(),numpy=np.random.get_state(),torch=torch.get_rng_state(),loader=gen.get_state()),last)
            print(json.dumps(dict(method=method,fold=fold,**row)),flush=True)
        model.load_state_dict(torch.load(d/'best_model.pt',map_location='cpu',weights_only=True))
        result=evaluate(model,val_dl,criterion,attention=method=='full')
        predictions(result,obj,te,fold,d/'predictions.tsv.gz')
        if method=='full':
            np.savez_compressed(d/'attention.npz',gene_ids=np.array(result['genes']),marks=np.array(MARKS),aggregation=result['aggregation'],cross=result['cross'],present=result['present'],axes=np.array(['gene','head','query_mark','key_mark']))
        metrics=result['metrics'];metrics.update(best_epoch=best_epoch,epochs_trained=len(history),best_validation_score=best,class_weights=weights.tolist(),parameter_count=sum(p.numel() for p in model.parameters()),fold=fold,protocol='dev_reused_holdout',all_input_missing=int(sum(not any(obj['modalities'][m]['modality_present'][i] for m in marks) for i in te)))
        assert best_epoch==int(pd.DataFrame(history).loc[pd.DataFrame(history).val_macro_f1.idxmax(),'epoch'])
        assert abs(metrics['macro_f1']-best)<1e-12
        save(metrics,d/'metrics.json')
        del train_dl,val_dl,model,opt;gc.collect()
    status(root,cell,method,state='completed')
