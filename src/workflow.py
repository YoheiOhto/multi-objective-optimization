"""Explicit, future-only entry points. Never invoked by rebuild.py."""
import json
from pathlib import Path
import numpy as np
from .core import digest,read,check,save
from .study import search,partition,evaluate,paired,figure4_plan,representative

def load_inputs(folder):
    folder=Path(folder)
    expected_files={'processed/master.tsv','validation/validation.tsv','candidates/pool.tsv',
                    'data_validation_test_and_HTS/all_data.tsv','data_validation_test_and_HTS/validation_data.tsv',
                    'splits/roles.tsv','lookup/index.tsv','lookup/parameters.json','lookup/distance.npy',
                    'lookup/similarity.npy','settings.json'}
    inventory=list(read(folder/'manifest.tsv'))
    check(len(inventory)==len(expected_files) and {r['file'] for r in inventory}==expected_files,'invalid lookup manifest')
    for item in inventory:
        path=folder/item['file']
        check(path.resolve().is_relative_to(folder.resolve()) and path.is_file()
              and digest(path)==item['sha256'],'changed lookup input')
    cfg=json.loads((folder/'settings.json').read_text())
    rows=list(read(folder/'processed/master.tsv'))
    for r in rows:
        for k in ('ga','binary'):
            check(r[k] in ('True','False'),'type')
            r[k]=r[k]=='True'
    index=list(read(folder/'lookup/index.tsv'))
    expected=[r for r in rows if r['ga']]+[r for r in rows if r['role']=='expert' and r['inchikey'] and r.get('structure_eligible','True')=='True']
    check([(str(i),r['id'],r['compound_id']) for i,r in enumerate(expected)]==
          [(r['position'],r['id'],r['compound_id']) for r in index],'index')
    m=[np.load(folder/'lookup'/(k+'.npy'),mmap_mode='r',allow_pickle=False) for k in ['similarity','distance']]
    check(all(a.shape==(len(index),len(index)) for a in m),'shape')
    y=np.array([float(r['response'] or 'nan') for r in index])
    check(set(cfg.get('held_out',[r['id'] for r in rows if r['split']=='test']))=={r['id'] for r in rows if r['split']=='test'},'holdout mismatch')
    pool=[r for r in rows if r['ga']]
    check(len({r['compound_id'] for r in pool})==len(pool),'duplicate GA structural unit')
    check(cfg.get('response_scale')=='raw_for_log_cv','rebuild pre-SI lookup')
    raw=np.array([float(r['value'] or 'nan') for r in expected])
    check(np.array_equal(y,raw,equal_nan=True),'lookup response scale mismatch')
    return cfg,rows,index,(*m,y)

def future_search(folder,out,k,run_id=None):
    cfg,rows,index,matrices=load_inputs(folder)
    check(cfg.get('method_approved') is True,'explicit method settings required')
    check(len({r['compound_id'] for r in rows if r['ga']})==sum(r['ga'] for r in rows),'structure')
    test=rows[0]['test']
    check(k==cfg['tests'][test][1],'S2 requires original panel size')
    check((cfg['population'],cfg['generations'],cfg['crossover'],cfg['mutation'])==(100,1000,.8,.2),'S2 configuration')
    check(cfg['normalization']=='robust_only' and cfg['representative_weights']==[10,2,1],'S3/S4 configuration')
    from .study import bind
    bind(cfg,Path(folder),index,rows[0]['test'],run_id or Path(out).name)
    panels=search(matrices,sum(r['ga'] for r in rows),k,rows[0]['binary'],cfg,out)
    save(out/'ids.tsv',index)
    if cfg['representative_weights'] is not None:
        ranked=representative(panels,cfg['representative_weights'])
        figure4_plan(ranked,[r['id'] for r in index],out/'checkpoint.json',out/'representative.tsv')
    return panels

def future_evaluation(folder,ids,run,out,params):
    import xgboost as xgb
    cfg,rows,_,_=load_inputs(folder)
    check(len(ids)==len(set(ids)),'duplicate evaluation IDs')
    selected=[r for r in rows if r['id'] in ids]
    check(len(selected)==len(ids),'invalid ids')
    if not selected or any(r['value']=='' for r in selected):
        return dict(status='unavailable',reason='missing_endpoint',value=None)
    train,test=partition(rows,ids,cfg['design'])
    binary=test[0]['binary']
    y=np.array([float(r['value']) for r in train])
    if binary and len(set(y))!=2:
        return dict(status='unavailable',reason='training_single_class',value=None)
    out.mkdir(parents=True,exist_ok=False)
    from .si import options_for
    options=options_for(params,ids,folder,cfg['seed'])
    save(out/'assignment.tsv',[dict(id=r['id'],role=role) for role,group in [('train',train),('eval',test)] for r in group])
    model=xgb.XGBRegressor(**options)
    model.fit(np.array([list(map(int,r['morgan'])) for r in train],dtype=np.uint8),y)
    model.save_model(out/'model.json')
    result=evaluate(model,test,run,out/'evaluation',binary,regression_scores=True)
    (out/'summary.json').write_text(json.dumps(dict(result=result,params=options,run=run,input=digest(Path(folder)/'manifest.tsv')),allow_nan=False))
    return result

def figure5_input(distances,scores,count,seed,path):
    from .inputs import paired_table
    return paired_table(distances,scores,count,seed,path)
