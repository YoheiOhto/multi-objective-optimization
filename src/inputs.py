"""Read validated exports without relying on private intermediate tables."""
from .core import ROOT,read,check,build,save,digest
from .prep import verify,record,reviews
import json

def config():
    return json.loads((ROOT/'configs/study.json').read_text())

def records(folder,test):
    verify(folder,test,config()['tests'][test])
    for r in read(folder/'data_validation_test_and_HTS'/test/'all_data.tsv'):
        yield r

def matrices(folder,test,out,*,design,normalization,held_out,method_approved):
    """Opt-in only. Never infer a test split from the current input order."""
    check(method_approved is True,'method approval required')
    cfg=config()
    cfg.update(design=design,normalization=normalization,method_approved=True)
    held=set(held_out)
    check(bool(held)==(design=='independent'),'test membership')
    rows=[]
    from .usage import permissions
    review=reviews()
    for a in records(folder,test):
        r=record(test,a['role'],int(a['old_row']),[a['old_cas'],a['original'],a['CanonicalSmiles']],review)
        check(r['id']==a['measurement_id'],'identifier')
        r['old_test']=r['id'] in held
        if r['old_test']: check(a['eligible']=='1','ineligible test')
        gates=permissions(a)
        r['structure_eligible']=gates['descriptor_eligible']
        if not (gates['binary_label_eligible'] or gates['quantitative_value_eligible']):
            r['reason']=r['reason'] or 'held'
        if a['role']=='pool' and a['eligible']!='1': r['reason']=r['reason'] or 'excluded'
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
    save(path,chosen)
    return dict(input_rows=len(rows),missing=len(rows)-len(valid),selected=len(chosen),seed=seed,sha256=digest(path))
