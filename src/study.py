"""Opt-in future operations. No import-time I/O."""
import hashlib,math,random,json,itertools
import numpy as np
from deap import base,tools
from scipy.special import gammaln

from .core import check,save,digest

class Fitness(base.Fitness):
    weights=(-1.,1.,1.)

class Panel(tuple):
    def __new__(cls,values):
        obj=super().__new__(cls,sorted(values))
        check(len(set(obj))==len(obj),'duplicate member')
        obj.fitness=Fitness()
        return obj

def fitness(panel,matrices,binary):
    s,d,y=matrices
    a,b=np.triu_indices(len(panel),1)
    ids=np.array(panel)
    v=y[ids]
    check(np.isfinite(v).all(),'ineligible response')
    n=len(panel)
    if binary:
        check(np.isin(v,[0,1]).all(),'binary')
        k=v.sum()
        f=gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)-n*math.log(2)
    else:
        check(np.all(v>0),'log CV requires positive raw toxicity')
        logs=np.log(v)
        mean=float(logs.mean())
        check(abs(mean)>1e-12,'undefined log CV near zero mean')
        f=float(logs.std(ddof=0))/mean
    return float(s[ids[a],ids[b]].sum()),float(d[ids[a],ids[b]].sum()),float(f)

def front(pop):
    final=tools.ParetoFront()
    final.update(pop)
    return list(final)

def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,allow_nan=False,separators=(',',':')).encode()).hexdigest()

def bind(cfg,folder,index,test,run):
    check(isinstance(run,str) and run.strip(),'search run ID')
    cfg.update(lookup_sha256=digest(folder/'manifest.tsv'),index_sha256=digest(folder/'lookup/index.tsv'),
               candidate_ids=[r['id'] for r in index if r['split']=='candidate'],test=test,search_run=run)
    return cfg

def search(matrices,n,k,binary,cfg,out):
    check(type(cfg['generations']) is int and cfg['generations']>=0 and type(cfg['population']) is int,'GA counts')
    check(all(0<=cfg[k]<=1 for k in ['mutation','crossover']),'GA probability')
    check(len(cfg['candidate_ids'])==n==len(set(cfg['candidate_ids'])),'candidate order')
    config_hash=fingerprint(cfg)
    size=cfg['population']
    check(1<k<n and 2<=size<=math.comb(n,k) and n<=len(matrices[2]),'population')
    check(np.isfinite(matrices[2][:n]).all(),'Unavailable candidate responses. See DATA_AVAILABILITY.md.')
    out.mkdir(parents=True,exist_ok=False)
    rng=random.Random(cfg['seed'])
    archive=tools.ParetoFront()
    def fill(parents):
        found={}
        for attempt in range(size*200):
            if not parents or attempt>size*100:
                child=rng.sample(range(n),k)
            else:
                u,v=rng.sample(parents,2)
                child=list(u)
                if rng.random()<cfg['crossover']:
                    left,right=sorted(set(u)-set(v)),sorted(set(v)-set(u))
                    count=rng.randint(1,len(left))
                    child=sorted((set(u)-set(rng.sample(left,count)))|set(rng.sample(right,count)))
                if rng.random()<cfg['mutation']:
                    child[rng.randrange(k)]=rng.choice(sorted(set(range(n))-set(child)))
            p=Panel(child)
            if p in found: continue
            p.fitness.values=fitness(p,matrices,binary)
            found[p]=p
            if len(found)==size: return list(found)
        raise ValueError('cannot fill distinct population')
    def serial(pop):
        return [dict(members=list(p),fitness=p.fitness.values) for p in pop]
    pop=[]
    with (out/'history.jsonl').open('x') as f:
        for g in range(cfg['generations']+1):
            children=fill(pop)
            archive.update(children)
            pop=tools.selNSGA2(list(dict.fromkeys(pop+children)),size)
            f.write(json.dumps(dict(config_hash=config_hash,generation=g,offspring=serial(children),selected=serial(pop),
                                    random_state=rng.getstate()))+'\n')
            f.flush()
    result=dict(config=cfg,config_hash=config_hash,final_front=serial(front(pop)),archive=serial(archive),
                history_sha256=digest(out/'history.jsonl'))
    (out/'checkpoint.json').write_text(json.dumps(result))
    return front(pop)

def representative(panels,weights):
    check(weights is not None and len(weights)==3 and np.asarray(weights).shape==(3,) and np.isfinite(weights).all() and min(weights)>=0 and sum(weights)>0,'author weights required')
    x=np.array([p.fitness.values for p in panels])*[-1,1,1]
    check(len(x)>0 and np.isfinite(x).all(),'invalid panel scores')
    scores=x@weights
    return sorted(zip(scores,panels),key=lambda z:(-z[0],tuple(z[1])))

def paired(distances,scores,count,seed):
    def index(rows):
        idx={(r['run'],r['test'],r['generation'],r['position']):r for r in rows}
        check(len(idx)==len(rows),'duplicate occurrence')
        return idx
    d,s=index(distances),index(scores)
    check(d.keys()==s.keys(),'missing occurrence')
    result=[]
    for key in sorted(s):
        check(all(k is not None and k!='' for k in key),'missing occurrence key')
        for field in ('source','config_hash','lookup_sha256','occurrence_id'):
            check(s[key].get(field) and s[key][field]==d[key].get(field),'missing or inconsistent '+field)
        check(s[key]['occurrence_id']==fingerprint([s[key]['source'],*key,sorted(s[key]['members'])]),'wrong occurrence')
        check(len(s[key]['members'])==len(set(s[key]['members']))>0,'duplicate member')
        check(sorted(d[key]['members'])==sorted(s[key]['members']),'members')
        result.append(s[key]|dict(distance=d[key]['distance']))
    return random.Random(seed).sample(result,count) if count<len(result) else result

def partition(rows,ids,design):
    check(len(set(ids))==len(ids) and len({r['id'] for r in rows})==len(rows),'duplicate ID')
    selected=[r for r in rows if r['id'] in ids]
    check(all(math.isfinite(float(r['value'])) for r in selected if r['value']!=''),'nonfinite endpoint')
    check(len(selected)==len(ids)>0 and all(r['value']!='' for r in selected),'Unavailable selection or held response. See DATA_AVAILABILITY.md.')
    if design=='independent':
        check(set(ids)=={r['id'] for r in rows if r['split']=='test'},'not the independent test set')
    else:
        check(design=='complement' and all(r['split'] in ('candidate','expert') for r in selected),'design')
    blocked={r['canonical'] for r in selected}
    train=[r for r in rows if r['ga'] and r['canonical'] not in blocked]
    check(train and all(r['value']!='' and math.isfinite(float(r['value'])) for r in train),'empty or invalid train')
    # Report collisions but do not drop stereoisomers or distinct measurements on this basis.
    train_bits={r.get('morgan') for r in train if r.get('morgan')}
    if any(r.get('morgan') in train_bits for r in selected):
        import warnings
        warnings.warn('Fingerprint collision across split; inspect chemical identity',RuntimeWarning)
    def cases(group):
        return {v for r in group for v in (json.loads(r['source_cas']) if r.get('source_cas') else [r['cas']]) if v}
    check(cases(train).isdisjoint(cases(selected)),'CAS overlap')
    check(not any(r['ga'] and r['split']!='candidate' for r in rows),'invalid training role')
    return train,selected

def evaluate(model,rows,run,out,binary,*,regression_scores=False):
    check(len({r['id'] for r in rows})==len(rows),'duplicate evaluation IDs')
    check(run,'missing run')
    if not rows or any(r['value']=='' for r in rows):
        return dict(status='unavailable',reason='missing_endpoint',auc=None,accuracy=None,f1=None,mse=None,rmse=None)
    x=np.array([list(map(int,r['morgan'])) for r in rows],dtype=np.uint8)
    y=np.array([float(r['value']) for r in rows])
    check(np.isfinite(y).all(),'nonfinite response')
    if binary:
        check(np.isin(y,[0,1]).all(),'labels')
        if regression_scores:
            p=np.asarray(model.predict(x))  # continuous scores, never clip for AUROC
        else:
            p=np.asarray(model.predict_proba(x))[:,list(model.classes_).index(1)]
            check(((0<=p)&(p<=1)).all(),'probability')
    else: p=np.asarray(model.predict(x))
    check(p.shape==y.shape and np.isfinite(p).all(),'predictions')
    out.mkdir(parents=True,exist_ok=False)
    save(out/'predictions.tsv',[dict(run=run,id=r['id'],truth=a,prediction=b,
        predicted_class=int(b>=.5) if binary else '') for r,a,b in zip(rows,y,p)])
    if not binary:
        mse=float(np.mean((p-y)**2))
        return dict(mse=mse,rmse=math.sqrt(mse))
    pred=p>=.5
    denom=int(pred.sum()+y.sum())
    metrics=dict(accuracy=float((pred==y).mean()),f1=float(2*y[pred].sum()/denom) if denom else None)
    if len(set(y))==1: return dict(auc=None,reason='single_class',**metrics)
    order=np.argsort(-p)
    ends=np.r_[np.flatnonzero(np.diff(p[order])),len(y)-1]
    t=np.r_[0,np.cumsum(y[order])[ends]/sum(y)]
    f=np.r_[0,np.cumsum(1-y[order])[ends]/sum(1-y)]
    save(out/'roc.tsv',[dict(run=run,fpr=a,tpr=b) for a,b in zip(f,t)])
    return dict(auc=float(np.trapezoid(t,f)),reason='',**metrics)

def figure4_plan(ranking,ids,input_path,out):
    score,p=ranking[0]
    cp=json.loads(input_path.read_text())
    check(cp['config_hash']==fingerprint(cp['config']),'checkpoint config')
    bound=cp['config']['candidate_ids']
    check(list(ids[:len(bound)])==bound,'representative ID order')
    check(any(r['members']==list(p) and np.allclose(r['fitness'],p.fitness.values,atol=0,rtol=0) for r in cp['final_front']),'not final front')
    save(out,[dict(lookup_sha256=cp['config']['lookup_sha256'],binding=fingerprint([cp['config']['lookup_sha256'],[ids[i] for i in p],list(p.fitness.values)]),red_line_source=json.dumps(p.fitness.values),panel_D=json.dumps([ids[i] for i in p]),
                   score=score,source_sha256=digest(input_path))])
