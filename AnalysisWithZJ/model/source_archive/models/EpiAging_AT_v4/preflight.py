"""Bounded architecture, input, spawn loader, resume, historical regression and report checks."""
import gc
import pickle
import tempfile
from copy import deepcopy
from common import *
from data.prepare_cohorts import prepare
from vendor.dataset_io import rf_features
import summarize_results
import analyze_attention

def regression():
    cell='liver_Hepatocytes';obj=load_dataset(cell)
    base=PROJECT/'output/EpiAging_AT_v3_A_log1p_extensions/liver_Hepatocytes/top50_random_seed42_20260910/cross_modality_attention'
    lookup={g:i for i,g in enumerate(obj['gene_ids'])};rows=[]
    for fold in range(1,6):
        d=base/f'fold_{fold:02d}';p=pd.read_csv(d/'predictions.tsv',sep='\t');te=[lookup[g] for g in p.gene_id]
        with (d/'scaler.pkl').open('rb') as stream:scalers=pickle.load(stream)
        model=make_model(MARKS,42+fold-1);model.load_state_dict(torch.load(d/'best_model.pt',map_location='cpu',weights_only=True))
        dl=loader(obj,te,MARKS,scalers,workers=2)
        result=evaluate(model,dl,torch.nn.CrossEntropyLoss(weight=torch.ones(3)))
        assert result['genes']==p.gene_id.tolist()
        error=float(np.max(np.abs(result['probs']-p[PROBS].to_numpy())))
        assert error<=1e-6 and np.array_equal(result['probs'].argmax(1),p.pred_label)
        rows.append(dict(fold=fold,n_genes=len(te),max_probability_error=error,checkpoint_sha256=sha(d/'best_model.pt'),scaler_sha256=sha(d/'scaler.pkl'),predictions_sha256=sha(d/'predictions.tsv')))
        del dl,model;gc.collect();print('Liver regression',rows[-1],flush=True)
    return rows

def architecture(obj,frame,root,cell):
    tr,te=indices(frame,1)
    with (root/'splits'/cell/'fold_01/scaler.pkl').open('rb') as stream:scalers=pickle.load(stream)
    short=[]
    for c in range(3):short+=frame[(frame.fold!=1)&(frame.label==c)].dataset_index.head(3).tolist()
    records=[]
    full=make_model(MARKS,42);common=deepcopy(full.state_dict())
    for marks in [MARKS,[MARKS[0]],MARKS[1:]]:
        dl=loader(obj,short,marks,scalers,workers=2,batch_size=9);b=next(iter(dl));model=make_model(marks,42)
        for k,v in model.state_dict().items():assert torch.equal(v,common[k])
        model.train();opt=torch.optim.AdamW(model.parameters(),lr=1e-4,weight_decay=1e-4)
        weights=core.compute_class_weights(obj['labels'][tr].numpy());criterion=torch.nn.CrossEntropyLoss(weight=weights)
        out=model(b['modalities']);loss=criterion(out['logits'],b['label']);loss.backward()
        assert model.cross_modality.attention.in_proj_weight.grad.abs().sum()>0
        assert all(model.modality_nets[m].input_proj.weight.grad.abs().sum()>0 for m in marks)
        before=model.cross_modality.attention.in_proj_weight.detach().clone();opt.step()
        assert not torch.equal(before,model.cross_modality.attention.in_proj_weight)
        model.eval();expected=model(b['modalities'])['logits'];saved=deepcopy(model.state_dict());model.load_state_dict(saved);assert torch.equal(expected,model(b['modalities'])['logits'])
        absent=deepcopy(b['modalities'])
        for m in marks:absent[m]['modality_present'].fill_(False);absent[m]['padding_mask'].fill_(True);absent[m]['x'].zero_()
        missing=model(absent);assert torch.isfinite(missing['logits']).all() and torch.all(missing['attn_weights']==0) and torch.all(missing['cross_attention']==0)
        if len(marks)>1:
            one=deepcopy(b['modalities']);one[marks[0]]['modality_present'].fill_(False);one[marks[0]]['padding_mask'].fill_(True)
            a=model(one);one[marks[0]]['x'].fill_(999);changed=model(one)
            assert torch.equal(a['logits'],changed['logits']) and torch.all(changed['cross_attention'][:,:,:,0]==0) and torch.all(changed['cross_attention'][:,:,0,:]==0)
            assert torch.all(changed['attn_weights'][:,0]==0)
        # Exact optimizer + RNG restore produces the same next update, with dropout enabled.
        model.train();state=deepcopy(model.state_dict());optimizer_state=deepcopy(opt.state_dict());rng=torch.get_rng_state()
        opt.zero_grad();criterion(model(b['modalities'])['logits'],b['label']).backward();opt.step();after=deepcopy(model.state_dict())
        model.load_state_dict(state);opt.load_state_dict(optimizer_state);torch.set_rng_state(rng)
        opt.zero_grad();criterion(model(b['modalities'])['logits'],b['label']).backward();opt.step()
        assert all(torch.equal(v,after[k]) for k,v in model.state_dict().items())
        records.append(dict(n_marks=len(marks),loss=float(loss.detach()),parameters=sum(p.numel() for p in model.parameters()),gradient_update_missing_save_load_resume='passed'))
        del dl,model,opt;gc.collect()
    # Longest real sequence batch in this cohort traverses the actual two-worker loader.
    lengths={i:max(int(obj['modalities'][m]['offsets'][i+1]-obj['modalities'][m]['offsets'][i]) for m in MARKS) for i in frame.dataset_index}
    longest=sorted(lengths,key=lengths.get,reverse=True)[:64]
    dl=loader(obj,longest,MARKS,scalers,workers=2);started=time.monotonic();b=next(iter(dl));full.eval()
    with torch.inference_mode():assert torch.isfinite(full(b['modalities'])['logits']).all()
    records.append(dict(longest_batch=len(longest),max_sequence=max(lengths.values()),seconds=time.monotonic()-started))
    x,names=rf_features(obj);assert x.shape[1]==72
    for i in short:
        for j,m in enumerate(MARKS):
            mod=obj['modalities'][m];a,z=map(int,mod['offsets'][i:i+2]);v=mod['tokens'][a:z][mod['valid_mask'][a:z]].numpy().astype(float)
            if len(v):
                expected=[v[:,0].mean(),v[:,0].std(),v[:,0].max(),v[:,1].mean(),v[:,1].std(),v[:,1].max(),v[:,2].mean(),v[:,2].std(),v[:,3].mean(),v[:,3].std(),v[:,4].mean(),len(v)]
                assert np.allclose(x[i,j*12:(j+1)*12],expected,rtol=1e-5,atol=1e-6)
            else:assert np.all(x[i,j*12:(j+1)*12]==0)
    del dl,full;gc.collect();return records

def report_smoke():
    # Fixture only, isolated temporary folder, never a reported experimental result.
    with tempfile.TemporaryDirectory(prefix='v4_report_test_') as tmp:
        root=Path(tmp);cell='fixture';base=root/'celltypes'/cell;rows=[]
        for f in range(1,6):
            for c in range(3): rows.append(dict(gene_id=f'g{f}_{c}',label=c,fold=f,dataset_index=len(rows)))
        co=pd.DataFrame(rows);write_tsv(co,root/'cohorts'/cell/'cohort.tsv')
        for method in all_methods():
            for f in range(1,6):
                sub=co[co.fold==f];d=base/method/f'fold_{f:02d}';d.mkdir(parents=True)
                probs=np.full((3,3),.1);np.fill_diagonal(probs,.8)
                p=sub[['gene_id','fold']].copy();p['true_label']=sub.label;p['pred_label']=sub.label
                for j,col in enumerate(PROBS):p[col]=probs[:,j]
                write_tsv(p,d/'predictions.tsv.gz');m=core.evaluate_predictions(np.arange(3),np.arange(3),probs);m['best_epoch']=1;save(m,d/'metrics.json')
                write_tsv(pd.DataFrame([dict(epoch=1,val_macro_f1=1.)]),d/'history.tsv')
                if method=='full':np.savez_compressed(d/'attention.npz',gene_ids=sub.gene_id.to_numpy(dtype=str),marks=np.array(MARKS),aggregation=np.full((3,6),1/6),cross=np.full((3,4,6,6),1/6),present=np.ones((3,6),bool))
        analyze_attention.run(root,cell);summarize_results.run(root,cell)
        assert json.loads((base/'comparison/validation.json').read_text())['methods']==20
    return 'passed; isolated fixture removed'

def training_smoke(root,cell,obj):
    import train_transformer
    frame=cohort(root,cell)
    tiny=frame.groupby(['fold','label'],group_keys=False).head(1).copy()
    with tempfile.TemporaryDirectory(prefix='v4_training_smoke_') as tmp:
        trial=Path(tmp);(trial/'manifest').mkdir();(trial/'status').mkdir()
        (trial/'manifest/execution.json').write_bytes((root/'manifest/execution.json').read_bytes())
        write_tsv(tiny,trial/'cohorts'/cell/'cohort.tsv')
        tr,te=indices(tiny,1);d=trial/'splits'/cell/'fold_01';d.mkdir(parents=True)
        with (d/'scaler.pkl').open('wb') as stream:pickle.dump(core.fit_scalers(obj,tr,MARKS),stream)
        train_transformer.run(trial,cell,obj,'full',folds=(1,),epochs=1)
        out=trial/'celltypes'/cell/'full'/'fold_01'
        checkpoint=torch.load(out/'last_checkpoint.pt',map_location='cpu',weights_only=False)
        assert checkpoint['epoch']==1 and checkpoint['history'][0]['epoch']==1
        (out/'metrics.json').unlink()  # temporary fixture only: exercise actual resume path
        train_transformer.run(trial,cell,obj,'full',folds=(1,),epochs=2)
        checkpoint=torch.load(out/'last_checkpoint.pt',map_location='cpu',weights_only=False)
        assert checkpoint['epoch']==2 and len(checkpoint['history'])==2
        assert json.loads((out/'metrics.json').read_text())['epochs_trained']==2
    return 'passed: actual disk checkpoint and resumed second epoch on 15-gene isolated fixture'

def run(root,cells):
    rows={}
    for cell in cells:
        obj=prepare(root,cell);frame=cohort(root,cell);rows[cell]=dict(architecture=architecture(obj,frame,root,cell),training_smoke=training_smoke(root,cell,obj));del obj;gc.collect()
    report_test=report_smoke();historical=regression()
    save(dict(status='passed',verified_at=now(),execution_sha256=sha(root/'manifest/execution.json'),cells=rows,report_smoke=report_test,liver_regression=historical),root/'manifest/preflight.json')
    print('V4 PREFLIGHT PASSED',flush=True)
