"""Explicit, offline research operations. Supply scientific choices at call time."""
import csv, json, random, math
from pathlib import Path
from collections import Counter
import numpy as np
from .core import check, save, read, digest
from .workflow import load_inputs
from .study import partition,evaluate,fitness
from .analysis import raw_ice,raw_toxcast

def sources(path,test,output,include=None):
    if test.startswith('09'):
        groups=raw_toxcast(path,test)
    else:
        check(callable(include),'explicit ICE inclusion rule required')
        groups=raw_ice(path,test,include)
    rows=[dict(CAS=c,source=json.dumps(record,sort_keys=True)) for c,items in groups.items() for record in items]
    check(rows,'empty sources')
    save(output,rows)
    return groups

def make_panel(folder,test,output):
    from .analysis import panel
    p=panel(folder,test)
    check(len({r['measurement_id'] for r in p})==len(p),'duplicate IDs')
    save(output,p)
    return [r['measurement_id'] for r in p]

def labels(path,column):
    with open(path,newline='',encoding='utf-8-sig') as f:
        rows=csv.DictReader(f,delimiter='\t' if str(path).endswith('.tsv') else ',')
        check(column in rows.fieldnames,'label column')
        return Counter(r[column] or 'missing' for r in rows)

def scores(folder,ids):
    cfg,rows,index,matrices=load_inputs(folder)
    positions={x['id']:int(x['position']) for x in index}
    check(all(i in positions for i in ids),'Unavailable structure or descriptor. Check specimen identity and docs/release.md.')
    members=[positions[i] for i in ids]
    check(len(members)==len(set(members))>1,'members')
    check(len({index[i]['compound_id'] for i in members})==len(ids),'structure')
    s,d,y=matrices
    if not np.isfinite(y[members]).all():
        i,j=np.array(members)[np.array(np.triu_indices(len(members),1))]
        return float(s[i,j].sum()),float(d[i,j].sum()),None
    return fitness(members,matrices,rows[0]['binary'])

def make_arrays(rows):
    check(rows and all(r['value']!='' for r in rows),'Unavailable labels. See DATA_AVAILABILITY.md.')
    return (np.array([list(map(int,r['morgan'])) for r in rows],dtype=np.uint8),
            np.array([float(r['value']) for r in rows]))

def optuna_search(folder,ids,space,scoring,direction,folds,trials,seed,output,model_factory=None):
    import optuna
    from sklearn.model_selection import GroupKFold,cross_val_score
    from xgboost import XGBClassifier,XGBRegressor
    cfg,rows,_,_=load_inputs(folder)
    train,_=partition(rows,ids,cfg['design'])
    x,y=make_arrays(train)
    groups=[r['canonical'] for r in train]
    splits=list(GroupKFold(n_splits=folds).split(x,y,groups))
    if train[0]['binary']:
        check(all(len(set(y[a]))==len(set(y[b]))==2 for a,b in splits),'single class inner fold')
    factory=model_factory or (XGBClassifier if train[0]['binary'] else XGBRegressor)
    check(direction in ('minimize','maximize') and trials>0 and space,'search design')
    def objective(trial):
        opts={k:getattr(trial,'suggest_'+kind)(k,*args) for k,(kind,args) in space.items()}
        model=factory(**opts,random_state=seed,n_jobs=1)
        values=cross_val_score(model,x,y,cv=splits,scoring=scoring,error_score='raise',n_jobs=1)
        check(np.isfinite(values).all(),'invalid fold')
        return float(values.mean())
    study=optuna.create_study(direction=direction,sampler=optuna.samplers.TPESampler(seed=seed))
    study.optimize(objective,n_trials=trials,n_jobs=1)
    with Path(output).open('x') as f:
        json.dump(dict(seed=seed,folds=folds,scoring=scoring,direction=direction,space=space,
             train_ids=[r['id'] for r in train],evaluation_ids=list(ids),best=study.best_params,
             trials=[dict(number=t.number,value=t.value,params=t.params) for t in study.trials]),f,allow_nan=False)
    return study.best_params

def evaluate_generations(folder,history,test,run,params,out,factory=None):
    from .analysis import generations
    from xgboost import XGBClassifier,XGBRegressor
    cfg,rows,_,_=load_inputs(folder)
    check(cfg['design']=='complement','independent holdout cannot score search members')
    binary=rows[0]['binary']
    model=factory or (XGBClassifier if binary else XGBRegressor)
    out.mkdir(exist_ok=False,parents=True)
    serial=iter(range(2**63-1))
    def measure(ids):
        train,target=partition(rows,ids,cfg['design'])
        x,y=make_arrays(train)
        if binary and len(set(y))!=2:return dict(score=None,reason='training_single_class')
        current=model(**dict(params,random_state=cfg['seed']))
        current.fit(x,y)
        i=next(serial)
        metrics=evaluate(current,target,f'{run}/{i}',out/str(i),binary)
        return dict(score=metrics['auc' if binary else 'mse'],reason=metrics.get('reason',''))
    generations(folder,history,test,run,measure,out/'scores.jsonl')

def group_statistics(a,b,test):
    from scipy import stats
    x,y=[np.asarray(g,dtype=float) for g in [a,b]]
    check(min(len(x),len(y))>=2 and np.isfinite(x).all() and np.isfinite(y).all(),'samples')
    sd=math.sqrt(((len(x)-1)*x.var(ddof=1)+(len(y)-1)*y.var(ddof=1))/(len(x)+len(y)-2))
    check(test in ('welch','mannwhitney'),'test')
    answer=stats.ttest_ind(x,y,equal_var=False) if test=='welch' else stats.mannwhitneyu(x,y,alternative='two-sided')
    return dict(test=test,statistic=float(answer.statistic),p=float(answer.pvalue),
                cohens_d=float((x.mean()-y.mean())/sd) if sd else None)

def distributions(groups,dest,*,bins,unit,representative=None,objective=None):
    import matplotlib.pyplot as plt
    from scipy.stats import gaussian_kde
    from .analysis import representative_line
    fig,ax=plt.subplots()
    metadata={}
    try:
        for name,values in groups.items():
            x=np.asarray(values,dtype=float)
            check(x.size and np.isfinite(x).all(),'values')
            ax.hist(x,bins=bins,density=True,label=name,alpha=.35)
            if x.size>1 and x.std()>0:
                grid=np.linspace(x.min(),x.max(),200)
                ax.plot(grid,gaussian_kde(x)(grid))
            metadata[name]=x.tolist()
        if representative is not None:
            metadata['panel_D']=representative_line(representative,ax,objective)
        ax.set(xlabel=unit,ylabel='Density')
        ax.legend()
        with dest.open('xb') as f:fig.savefig(f,format='png',metadata={'Inputs':json.dumps(metadata)})
    finally:plt.close(fig)

def render_panel(path,folder,dest):
    from rdkit.Chem import Draw
    from rdkit import Chem
    plan,=read(path)
    ids=json.loads(plan['panel_D'])
    _,rows,_,_=load_inputs(folder)
    smiles={r['id']:r['smiles'] for r in rows}
    image=Draw.MolsToGridImage([Chem.MolFromSmiles(smiles[i]) for i in ids],legends=ids)
    with dest.open('xb') as f:image.save(f,format='PNG')

def metric_grid(groups,dest):
    """Rows are assays, columns are metrics. Inputs are already matched."""
    import matplotlib.pyplot as plt
    check(groups,'no assays')
    metrics=list(next(iter(groups.values())))
    check(metrics and all(list(row)==metrics for row in groups.values()),'metric order')
    fig,axes=plt.subplots(len(groups),len(metrics),squeeze=False,
                          figsize=(4*len(metrics),3*len(groups)),layout='constrained')
    try:
        for line,(test,row) in zip(axes,groups.items()):
            for ax,metric in zip(line,metrics):
                series=row[metric]
                valid={name:[float(v) for v in values if v is not None] for name,values in series.items()}
                flat=[v for values in valid.values() for v in values]
                check(np.isfinite(flat).all(),'nonfinite')
                if flat:
                    bins=np.histogram_bin_edges(flat,bins='auto')
                    for name,x in valid.items():
                        if x: ax.hist(x,bins=bins,alpha=.35,label=name)
                    ax.legend()
                else:
                    ax.text(.5,.5,'Unavailable',ha='center',transform=ax.transAxes)
                ax.set(title=test,xlabel=metric,ylabel='Count')
        with dest.open('xb') as stream:
            fig.savefig(stream,format='png',metadata={'Inputs':json.dumps(groups,allow_nan=False)})
    finally: plt.close(fig)
