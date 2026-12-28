"""Reconstruct local study inputs without distributing source measurements."""
import argparse
import hashlib
import json
from pathlib import Path
from .core import ROOT,check,read,save
from .usage import units,permissions

META=ROOT/'configs/repair'

def check_baseline(base):
    files=list(read(META/'baseline.tsv'))
    check(len({r['path'] for r in files})==len(files)==52,'baseline inventory')
    for r in files:
        path=base/r['path']
        h=hashlib.sha1(b'blob %d\0'%path.stat().st_size,usedforsecurity=False)
        with path.open('rb') as stream:
            for block in iter(lambda:stream.read(1048576),b''):
                h.update(block)
        check(h.hexdigest()==r['git_blob'],'wrong archived input: '+r['path'])

def screen(rows,test):
    limits={r['measurement_id']:r['restriction'] for r in read(META/'restrictions.tsv')}
    for r in rows:
        key=r['measurement_id']
        # No archived source inspection took place. Empty is distinct from zero matches.
        r.update(evidence_class='',decision='',source_count='',representative='',
                 structure_group=test+'/'+r['compound_id'])
        if r['role']=='expert':
            r.update(severity='',quantitative_ready=0,decision='await_evidence')
            if limits.get(key)=='hold_structure':
                r.update(evidence_class='E',decision='hold_structure')
            if limits.get(key)=='lower_bound':
                r.update(operator='>',evidence_class='D',decision='lower_bound',unit='mg/kg')
        elif r['status']=='E':
            r['decision']='different_labels' if 'conflicting_structure_label' in r['observations'] else 'distinct_or_unverified_samples'

def table(folder,test):
    return list(read(folder/'data_validation_test_and_HTS'/test/'all_data.tsv'))

def audit(folder,evidence):
    summary=list(read(META/'counts.tsv'))
    check(len({r['test'] for r in summary})==len(summary)==13,'assays')
    total=0
    for rec in summary:
        t=rec['test']
        rows=table(folder,t)
        experts=[permissions(r) for r in rows if r['role']=='expert']
        pool=[r for r in rows if r['role']=='pool']
        total+=len(rows)
        sizes=dict(original_pool=len(pool),panel=len(experts),
                   standard=len(list(units(rows))),concordant=len(list(units(rows,include_concordant=True))),
                   expert_overlap=sum(r['split']=='excluded_expert' for r in pool),
                   duplicate_hold=sum(r['status']=='E' for r in pool),
                   label_conflict=sum(r['decision']=='different_labels' for r in pool))
        for col,flag in [('structure','structure_eligible'),('descriptor','descriptor_eligible'),
                         ('overlap','overlap_check_eligible'),('continuous_db','quantitative_value_eligible'),
                         ('binary_db','binary_label_eligible'),('source_verified','database_verified')]:
            sizes[col]=sum(e[flag] for e in experts)
        check(not any(e['primary_source_verified'] for e in experts),'unexpected primary study claim')
        for k,v in sizes.items():
            expected=0 if (k.endswith('_db') or k=='source_verified') and not evidence else int(rec[k])
            check(v==expected,f'{t}/{k}: {v} vs {expected}')
    check(total==76163,'incomplete study')

def export(folder,dest,mode):
    from .inputs import config,records
    check(mode in ('standard','concordant'),'unknown mode')
    dest.mkdir(parents=True,exist_ok=False)
    for t in config()['tests']:
        rows=list(records(folder,t))
        data=list(units(rows,include_concordant=mode=='concordant'))
        check(len(data)==len({r['unit_id'] for r in data}),'duplicate unit')
        for item in data:
            item['measurement_ids']=json.dumps(item['measurement_ids'])
        save(dest/(t+'.tsv'),data)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('folder',type=Path)
    parser.add_argument('dest',type=Path)
    parser.add_argument('--mode',choices=['standard','concordant'],default='standard')
    args=parser.parse_args()
    export(args.folder,args.dest,args.mode)
