"""Read validated exports without relying on private intermediate tables."""
from .core import ROOT,read,check,build,save,digest
from .prep import verify,record
import json

def config():
    return json.loads((ROOT/'configs/study.json').read_text())

def records(folder,test):
    tests=config()['tests']
    verify(folder,test,tests[test],tests)
    for r in read(folder/'data_validation_test_and_HTS'/test/'all_data.tsv'):
        yield r

def matrices(folder,test,out,*,design,normalization,held_out,method_approved,candidate_mode='standard'):
    """Opt-in only. Never infer a test split from the current input order."""
    check(method_approved is True,'method approval required')
    cfg=config()
    check(candidate_mode in ('standard','concordant'),'candidate mode')
    cfg.update(candidate_mode=candidate_mode,design=design,normalization=normalization,method_approved=True)
    held=set(held_out)
    check(bool(held)==(design=='independent'),'test membership')
    rows=[]
    from .usage import permissions
    data=list(records(folder,test))
    from .usage import units
    extra=[u for u in units(data,include_concordant=True) if u['alternative']] if candidate_mode=='concordant' else []
    by_id={a['measurement_id']:a for a in data}
    absorbed={mid for u in extra for mid in u['measurement_ids']}
    for a in data:
        if a['measurement_id'] in absorbed: continue
        r=record(test,a['role'],int(a['old_row']),[a['old_cas'],a['original'],a['CanonicalSmiles']],{})
        r['operator']=a['operator']
        check(r['id']==a['measurement_id'],'identifier')
        r['old_test']=r['id'] in held
        if r['old_test']: check(a['eligible']=='1','ineligible test')
        gates=permissions(a)
        r['structure_eligible']=gates['descriptor_eligible']
        if not (gates['binary_label_eligible'] or gates['quantitative_value_eligible']):
            r['reason']=r['reason'] or 'held'
        if a['role']=='pool' and a['eligible']!='1': r['reason']=r['reason'] or 'excluded'
        rows.append(r)
    for u in extra:
        ids=u['measurement_ids']
        sources=[by_id[i] for i in ids]
        check(all(s['canonical']==u['canonical'] for s in sources),'unit membership')
        r=record(test,'pool',0,['',str(u['value']),u['canonical']],{})
        r.update(id='unit/'+u['unit_id'],row='',source_ids=json.dumps(ids),
                 source_cas=json.dumps([s['CAS'] for s in sources]),structure_eligible=True)
        r['old_test']=r['id'] in held
        rows.append(r)
    check(held<={r['id'] for r in rows},'unknown test IDs')
    return build(rows,cfg,out)

def toxcast_sources(test):
    if test=='0907': return ['ERa_ago','ERa_anta']
    code,sense=test.split('_')
    check(sense in ('ago','anta'),'unknown endpoint')
    return [r+'_'+sense for r in {'0901':['ERa','ERb'],'0902':['ERa'],'0904':['AR'],'0905':['AR']}[code]]

def eligible(folder,test):
    return [r for r in records(folder,test) if r['eligible']=='1']

def paired_table(distances,scores,count,seed,path):
    from .study import paired
    import math
    rows=paired(distances,scores,len(scores),seed)
    valid=[]
    for row in rows:
        if row['score'] is None:
            check(row.get('reason'),'missing reason')
            continue
        check(math.isfinite(row['distance']) and math.isfinite(row['score']),'nonfinite')
        valid.append(row)
    check(valid and count>0,'no valid points')
    import random
    chosen=random.Random(seed).sample(valid,count) if len(valid)>count else valid
    save(path,[dict(r,members=json.dumps(r['members'])) for r in chosen])
    return dict(input_rows=len(rows),missing=len(rows)-len(valid),selected=len(chosen),seed=seed,sha256=digest(path))
