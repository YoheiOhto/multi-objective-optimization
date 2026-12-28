"""Explicit operations for new, reviewed analyses only. Never load legacy results."""
from pathlib import Path
from .core import check,read,save,digest,FP
from .inputs import records,eligible,toxcast_sources
from .workflow import load_inputs,future_evaluation
from .evidence import ice
import random, json, math, csv
from collections import Counter,defaultdict
from rdkit import Chem
import numpy as np

def raw_ice(path,test,select):
    """A curator supplies the study, species, unit and censoring rules."""
    check(test in ('0701','0702','1001','1002'),'ICE endpoint')
    groups=defaultdict(list)
    for line,cas,fields in ice(Path(path),'G' if test.startswith('07') else 'F'):
        if cas and fields and select(fields):
            groups[cas].append(dict(measurement=f'{test}/{line}',fields=fields))
    return dict(groups)

def raw_toxcast(path,test):
    wanted=set(toxcast_sources(test))
    groups=defaultdict(list)
    for i,r in enumerate(read(path),2):
        name=r['aenm']
        if 'TOX21' not in name: continue
        for key in sorted(wanted):
            rec,sense=key.split('_')
            if '_'+rec+'_' in name and ('Agonist' if sense=='ago' else 'Antagonist') in name:
                groups[r['casn'].strip()].append(dict(line=i,endpoint=name,hit=r['hitc'],assay=r['aeid']))
    return dict(groups)

def panel(folder,test):
    return [r for r in records(folder,test) if r['role']=='expert']

def balance(folder,test):
    return Counter((r['role'],r['split'],r['severity'] or 'held') for r in records(folder,test))

def embedding(folder,test,seed,**options):
    from umap import UMAP
    rows=eligible(folder,test)
    x=np.array([list(FP.GetFingerprint(Chem.MolFromSmiles(r['canonical']))) for r in rows],dtype=bool)
    coords=UMAP(n_components=2,metric='jaccard',random_state=seed,**options).fit_transform(x)
    return [dict(id=r['measurement_id'],x=float(a) if np.isfinite([a,b]).all() else '',y=float(b) if np.isfinite([a,b]).all() else '',status='ready' if np.isfinite([a,b]).all() else 'unavailable') for r,(a,b) in zip(rows,coords)]

def comparison(folder,k,count,seed):
    """Use the verified pool for this design, including its test boundary."""
    cfg,rows,_,_=load_inputs(folder)
    ids=sorted(r['id'] for r in rows if r['ga'])
    check(0<k<=len(ids) and 0<count<=math.comb(len(ids),k),'sample size')
    rng=random.Random(seed)
    panels={}
    for _ in range(100*count):
        members=tuple(sorted(rng.sample(ids,k)))
        panels.setdefault(members,dict(position=len(panels),members=list(members),seed=seed))
        if len(panels)==count: return list(panels.values())
    raise ValueError('insufficient distinct panels')

def generations(folder,history,test,run,evaluator,output):
    """The callback accepts fixed IDs. No hidden training or resampling."""
    _,rows,index,_=load_inputs(folder)
    check(all(r['test']==test for r in rows),'assay mismatch')
    source=digest(history)
    checkpoint=json.loads(Path(history).with_name('checkpoint.json').read_text())
    check(checkpoint['history_sha256']==source,'history checksum')
    check(checkpoint['config'].get('lookup_sha256')==digest(Path(folder)/'manifest.tsv'),
          'history requires its original verified lookup; use future_search')
    with open(history) as f, Path(output).open('x') as dest:
        for g,line in enumerate(f):
            block=json.loads(line)
            check(block['generation']==g,'generation gap')
            for i,p in enumerate(block['selected']):
                check(all(0<=j<len(index) and index[j]['split']=='candidate' for j in p['members']),'index')
                ids=[index[j]['id'] for j in p['members']]
                check(len(set(ids))==len(ids),'member collision')
                result=evaluator(ids)
                rec=dict(test=test,run=run,generation=g,position=i,members=ids,source=source,
                         score=result['score'],reason=result.get('reason',''))
                check(rec['score'] is not None or rec['reason'],'undefined score')
                dest.write(json.dumps(rec,allow_nan=False)+'\n')

def tune(folder,ids,folds,proposals,loss,seed):
    """Finite, declared parameter grid and structure-disjoint inner folds."""
    from .study import partition
    from sklearn.model_selection import GridSearchCV,GroupKFold
    from xgboost import XGBClassifier,XGBRegressor
    cfg,rows,_,_=load_inputs(folder)
    train,_=partition(rows,ids,cfg['design'])
    model=XGBClassifier if train[0]['binary'] else XGBRegressor
    x=np.asarray([list(map(int,r['morgan'])) for r in train],dtype=np.uint8)
    cv=GridSearchCV(model(random_state=seed,n_jobs=1),proposals,scoring=loss,
                    cv=GroupKFold(folds),refit=False,error_score='raise')
    cv.fit(x,[float(r['value']) for r in train],groups=[r['canonical'] for r in train])
    return cv.best_params_

def statistics(points,method,duplicates):
    from scipy import stats
    check(duplicates in ('occurrences','reject'),'duplicate policy')
    valid=[r for r in points if r['score'] is not None]
    check(len(valid)>=2 and all(math.isfinite(float(r[k])) for r in valid for k in ['score','distance']),'values')
    if duplicates=='reject':
        check(len({tuple(sorted(json.loads(r['members']) if isinstance(r['members'],str) else r['members'])) for r in valid})==len(valid),'repeated membership')
    func={'spearman':stats.spearmanr,'pearson':stats.pearsonr}[method]
    return func([r['distance'] for r in valid],[r['score'] for r in valid])

def plot_points(path,dest,kind):
    import matplotlib.pyplot as plt
    rows=list(read(path))
    if kind=='embedding': rows=[r for r in rows if r.get('status')=='ready']
    x,y={'scatter':('distance','score'),'embedding':('x','y'),'roc':('fpr','tpr')}[kind]
    fig,ax=plt.subplots()
    try:
        draw=ax.plot if kind=='roc' else ax.scatter
        draw([float(r[x]) for r in rows],[float(r[y]) for r in rows])
        ax.set(xlabel=x,ylabel=y)
        if not rows: ax.set_title('Unavailable')
        with Path(dest).open('xb') as f: fig.savefig(f,format='png',metadata={'Source':digest(path)})
    finally: plt.close(fig)

def representative_line(path,axis,objective):
    row,=list(read(path))
    members=json.loads(row['panel_D'])
    axis.axvline(json.loads(row['red_line_source'])[objective],color='red',label=json.dumps(members))
    return members
