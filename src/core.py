import csv, hashlib, json, math, re
from pathlib import Path
from collections import defaultdict
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import Crippen, rdMolDescriptors, rdFingerprintGenerator

ROOT = Path(__file__).resolve().parents[1]
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

def check(ok, message):
    if not ok:
        raise ValueError(message)

def digest(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def read(path):
    with open(path, encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')

def save(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('x', newline='', encoding='utf8') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def cas_ok(c):
    if not re.fullmatch(r'[1-9][0-9]{1,6}-[0-9]{2}-[0-9]', c):
        return False
    return sum(i*int(d) for i,d in enumerate(c[:-1].replace('-','')[::-1],1))%10 == int(c[-1])

def chemistry(s):
    m = Chem.MolFromSmiles(s) if s and not re.search(r'\s',s) else None
    if not m or not m.GetNumAtoms():
        return {}
    key = Chem.MolToInchiKey(m)
    t = rdMolDescriptors.CalcTPSA(m)
    l = Crippen.MolLogP(m)
    check(math.isfinite(l) and math.isfinite(t) and t>=0,'descriptors')
    canonical = Chem.MolToSmiles(m, isomericSmiles=True)
    return dict(compound_id=hashlib.sha256(canonical.encode()).hexdigest(),
                canonical=canonical, inchikey=key, fragments=len(Chem.GetMolFrags(m)),
                stereo=str(Chem.FindMolChiralCenters(m,includeUnassigned=True)),
                connectivity=Chem.MolToSmiles(m,isomericSmiles=False),
                mol_logp=l,tpsa=t,morgan=FP.GetFingerprint(m).ToBitString())

def prepare(rows, cfg):
    groups=defaultdict(list)
    experts=defaultdict(set)
    held=set()
    ids=set()
    for r in rows:
        check(r['id'] not in ids and r['role'] in ('pool','expert'),'id/role')
        ids.add(r['id'])
        r.update(chemistry(r['smiles']))
        r['cas']=r['raw_cas'].strip()
        reasons=[]
        if r.get('source_ids'):
            check(cfg.get('candidate_mode')=='concordant' and r['role']=='pool'
                  and r['id']=='unit/'+r['test']+'/'+r['compound_id'] and not r['cas']
                  and len(json.loads(r['source_ids']))==len(json.loads(r['source_cas']))>1
                  and all(cas_ok(c) for c in json.loads(r['source_cas'])),'invalid merged unit')
        elif not cas_ok(r['cas']): reasons.append('cas')
        if not r.get('inchikey'): reasons.append('structure')
        if r['reason']: reasons.append(r['reason'])
        if r['operator']!='=': reasons.append('nonexact')
        try:
            y=float(r['original'])
            if not math.isfinite(y) or (r['binary'] and y not in (0,1)): raise ValueError
        except ValueError:
            reasons.append('value')
        r['flags']=','.join(reasons)
        for k in ('cas','canonical','morgan','connectivity'):
            if r.get(k):
                groups[k,r[k]].append(r)
                if r['role']=='expert': experts[k].add(r[k])
        if r['old_test']:
            held.add(r.get('canonical'))
    for r in rows:
        reasons=[]
        for k in ('cas','canonical','morgan','connectivity'):
            g=groups.get((k,r.get(k)),[])
            r[k+'_count']=len(g)
            r[k+'_expert']=r.get(k) in experts[k]
            if k in ('cas','canonical') and len(g)>1:
                if len({a.get('canonical') for a in g})>1 or len({a['original'] for a in g})>1:
                    reasons.append('conflict_'+k)
                if sum(a['role']==r['role'] for a in g)>1:
                    reasons.append('duplicate_'+k)
        r['flags']=','.join(filter(None,[r['flags'],*reasons]))
        r['value']='' if r['flags'] else r.get('accepted',r['original'])
        if r['role']=='expert':
            r['split']='expert'
        elif ('cas' in cfg['exclude'] and r['cas_expert']) or ('structure' in cfg['exclude'] and r['canonical_expert']):
            r['split']='excluded_expert'
            r['value']=''
        elif r['flags']:
            r['split']='hold'
        elif cfg['design']=='independent' and r['canonical'] in held:
            r['split']='test'
        else:
            r['split']='candidate'
        r['ga']=r['random_pool']=r['split']=='candidate'
    keys=dict.fromkeys(dict.fromkeys(k for r in rows for k in r),'')
    return [keys|r for r in rows]

def lookup(rows, out, cfg):
    pool=[r for r in rows if r['ga']]
    panel=[r for r in rows if r['role']=='expert' and r.get('inchikey') and r.get('structure_eligible',True)]
    n=len(pool)
    check(n>=2,'pool')
    check(all(math.isfinite(r['tpsa']) and r['tpsa']>=0 and math.isfinite(r['mol_logp']) for r in pool+panel),'invalid descriptors')
    order=pool+panel
    check(not ({r['canonical'] for r in pool}&{r['canonical'] for r in rows if r['split']=='test'}),'leak')
    x=np.array([[r['mol_logp'],r['tpsa']] for r in order])
    def robust(a):
        q,m,p=np.percentile(a[:n],[25,50,75],axis=0)
        scale=np.where(p>q,p-q,1.)/1.3489795003921634
        return (a-m)/scale,m.tolist(),scale.tolist()
    z,center,scale=robust(x)
    y=np.array([float(r['value']) if r['value']!='' else np.nan for r in order])
    yc,ys=0,1
    if not pool[0]['binary']:
        check(cfg.get('response_scale')=='raw_for_log_cv' and np.all(y[:n]>0),'positive raw toxicity required')
    idx=[dict(position=i,id=r['id'],compound_id=r['compound_id'],split=r['split'],
              response='' if np.isnan(y[i]) else y[i],flags=r['flags']) for i,r in enumerate(order)]
    save(out/'index.tsv',idx)
    fps=[DataStructs.CreateFromBitString(r['morgan']) for r in order]
    size=len(order)
    def matrix(name):
        return np.lib.format.open_memmap(out/(name+'.npy'),mode='w+',dtype='float64',shape=(size,size))
    sim,dist=matrix('similarity'),matrix('distance')
    b=cfg['block']
    high=0
    for i in range(0,size,b):
        for j in range(i,min(i+b,size)):
            sim[j]=DataStructs.BulkTanimotoSimilarity(fps[j],fps)
        dist[i:i+b]=np.linalg.norm(z[i:i+b,None,:]-z,axis=2)
        if i<n: high=max(high,float(dist[i:min(i+b,n),:n].max()))
    divisor=high if cfg['normalization']=='candidate_max' else 1.
    check(divisor>0,'zero diameter')
    for i in range(0,size,b): dist[i:i+b]/=divisor
    for a,d in [(sim,1),(dist,0)]:
        a.flush()
        check(a.shape==(size,size) and np.all(a.diagonal()==d),'shape/diagonal')
        for i in range(0,size,b):
            u=a[i:i+b]
            check(np.isfinite(u).all() and (u>=0).all() and np.array_equal(u,a[:,i:i+b].T),'matrix')
            if d: check((u<=1).all(),'similarity range')
    check([r['id'] for r in read(out/'index.tsv')]==[r['id'] for r in order],'order')
    info=dict(center=center,scale=scale,response_center=yc,response_scale=ys,divisor=divisor,
              reference_count=n,index_sha256=digest(out/'index.tsv'),shape=[size,size])
    (out/'parameters.json').write_text(json.dumps(info,indent=2))
    return sim,dist,y

def build(rows, cfg, out, *, expected=None):
    check(cfg['design'] in ('independent','complement') and cfg['block']>0,'config')
    check(cfg['normalization'] in ('candidate_max','robust_only'),'scale')
    check(set(cfg['exclude'])<=set(['cas','structure']),'exclusions')
    out.mkdir(parents=True,exist_ok=False)
    table=prepare(rows,cfg)
    if expected is not None:
        actual={r['id']:float(r['value']) for r in table if r['split'] in ('candidate','test')}
        check(actual==expected,'release/lookup candidate ID or response mismatch')
        check({r['id'] for r in table if r['split']=='test'}==set(cfg['held_out']),'test mismatch')
    exp=[r for r in table if r['role']=='expert']
    pool=[r for r in table if r['ga']]
    for name,sub in [('processed/master',table),('validation/validation',exp),('candidates/pool',pool),
                     ('data_validation_test_and_HTS/all_data',table),('data_validation_test_and_HTS/validation_data',exp)]:
        save(out/(name+'.tsv'),sub)
    for p,q in [('processed/master','all_data'),('validation/validation','validation_data')]:
        check(digest(out/(p+'.tsv'))==digest(out/'data_validation_test_and_HTS'/(q+'.tsv')),'public parity')
    save(out/'splits/roles.tsv',[{k:r[k] for k in ('id','old_test','split','ga','random_pool','flags')} for r in table])
    matrices=lookup(table,out/'lookup',cfg)
    (out/'settings.json').write_text(json.dumps(cfg,sort_keys=True))
    save(out/'manifest.tsv',[dict(file=str(p.relative_to(out)),sha256=digest(p)) for p in sorted(out.rglob('*')) if p.is_file()])
    return table,matrices
