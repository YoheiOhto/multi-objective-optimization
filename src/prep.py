"""Offline rebuild. No search, prediction, training or plotting entry point."""
import argparse,csv,json,os,platform
from importlib.metadata import version
from collections import Counter,defaultdict
from pathlib import Path
from .core import ROOT,check,read,save,build,digest

def lines(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        yield from csv.reader(f,delimiter='\t')

def record(t,role,i,parts,review):
    cas,y,s=parts[:3]
    extra=review.get((t,str(i)),{}) if role=='expert' else {}
    check(extra.get('cas',cas.strip())==cas.strip(),'review key mismatch')
    return dict(id=f'{t}/{role}/{i}',test=t,role=role,row=i,raw_cas=cas,
                original=y,smiles=s,binary=not t.startswith('07'),old_test=False,
                reference=extra.get('reference',''),operator=extra.get('operator') or '=',
                pc10=extra.get('pc10',''),pc50=extra.get('pc50',''),
                reason=extra.get('reason',''),source=extra.get('source',''),
                reference_unit='mg/kg' if extra and t=='0702' else '')

TARGETS={
    ('0701','64'):'source_review',('0701','69'):'sample_review',
    ('0702','43'):'sample_review',('0702','44'):'lower_bound',
    ('0702','49'):'sample_conditions_pending',('0702','50'):'lower_bound',
    ('0902_ago','78'):'endpoint_pending'}

def reviews():
    path=ROOT/'configs/review.tsv'
    if not path.exists(): return {}
    rows=list(read(path))
    idx={(r['test'],r['row']):r for r in rows}
    check(len(rows)==len(idx) and set(idx)==set(TARGETS),'review IDs')
    for (t,num),r in idx.items():
        check(set(r)==set('test row cas reference operator pc10 pc50 reason source'.split()),'review columns')
        legacy=list(lines(ROOT/'data/processed'/t/'validation_pubchem.tsv'))[int(num)-1]
        check(r['cas']==legacy[0].strip() and r['reason']==TARGETS[t,num] and r['source'].strip(),'review provenance')
        check(r['operator']==('>' if r['reason']=='lower_bound' else ''),'review operator')
        if t.startswith('07'):
            check(not r['pc10'] and not r['pc50'] and math.isfinite(float(r['reference']))
                  and float(r['reference'])>0,'review value')
            if r['operator']:check(float(r['reference'])==float(legacy[1]),'bound mismatch')
        else:check(not r['reference'] and (r['pc10'],r['pc50'])==('P','N'),'PC thresholds')
    return idx

from .core import prepare,chemistry,lookup

import math

def snapshot(base,t,sizes,review):
    p=base/'data/processed'/t
    view=base/'data_validation_test_and_HTS'/t
    pub=list(read(view/'all_data.tsv'))
    check(len(pub)==sum(sizes) and pub[sizes[0]:]==list(read(view/'validation_data.tsv')),t+' public mismatch')
    rows=[]
    for role,file,total in zip(('pool','expert'),('cas_sev_use','validation_pubchem'),sizes):
        old=list(lines(p/(file+'.tsv')))
        check(len(old)==total,t+' count')
        for i,fields in enumerate(old,1):
            item=pub[len(rows)]
            check(set(item)=={'CAS','severity','CanonicalSmiles','xlogp','tpsa'},'legacy schema')
            check(len(fields)==(3 if role=='pool' else 5),'field count')
            r=record(t,role,i,fields,review)
            check(item['CAS'].strip()==fields[0].strip() and item['CanonicalSmiles']==fields[2]
                  and (item['severity']==fields[1] or float(item['severity'])==float(fields[1])),r['id']+' conflicting legacy views')
            r.update(input_file=file+'.tsv',legacy_xlogp=item['xlogp'],legacy_tpsa=item['tpsa'],
                     name='',unit=r['reference_unit'] if r['operator']=='>' else '',
                     source_status='review' if r['reason'] else 'archived_only')
            rows.append(r)
    return rows

def public_rows(rows,cfg):
    table=prepare(rows,cfg)
    result=[]
    for x in table:
        # Old test assignments are intentionally absent in these input-only views.
        allowed=x['split']=='candidate'
        result.append(dict(CAS=x['cas'],severity=x['value'],CanonicalSmiles=x['smiles'],
            xlogp='',tpsa=x['tpsa'],mol_logp=x['mol_logp'],canonical=x['canonical'],
            compound_id=x['compound_id'],measurement_id=x['id'],inchikey=x['inchikey'],
            role=x['role'],eligible=int(allowed),flags=x['flags'],original=x['original'],
            operator=x['operator'],unit=x['unit'],name=x['name'],source_status=x['source_status'],
            reference=x['reference'],reference_unit=x['reference_unit'],source=x['source'],
            pc10=x['pc10'],pc50=x['pc50'],old_cas=x['raw_cas'],old_row=x['row'],
            corrected_value='',correction_id='',correction_source='',correction_reason='',
            legacy_xlogp=x['legacy_xlogp'],legacy_tpsa=x['legacy_tpsa'],
            fingerprint_overlap=int(x['morgan_expert']),split=x['split']))
    return result

def provenance(tests,mode):
    return dict(mode=mode,tests=tests,python=platform.python_version(),
                packages={k:version(k) for k in ('rdkit','numpy')},
                config={p:digest(ROOT/'configs'/p) for p in ('study.json','repair/baseline.tsv','repair/counts.tsv','repair/restrictions.tsv')},
                inputs={r['path']:r['git_blob'] for r in read(ROOT/'configs/repair/baseline.tsv')},
                review=digest(ROOT/'configs/review.tsv') if mode=='evidence' else None)

def check_manifest(base,tests,expected=None):
    """Recompute the canonical inventory. Never follow paths from a manifest."""
    check(base.is_dir() and not base.is_symlink(),'invalid export root')
    check((base/'manifest.tsv').is_file(),'Legacy or incomplete export. Regenerate from authorized inputs.')
    files={'counts.tsv','provenance.json'}
    for test in tests:
        files.update({
            f'data/processed/{test}/cas_sev_use.tsv',
            f'data/processed/{test}/validation_pubchem.tsv',
            f'data_validation_test_and_HTS/{test}/all_data.tsv',
            f'data_validation_test_and_HTS/{test}/validation_data.tsv'})
    dirs={str(parent) for file in files for parent in Path(file).parents if str(parent)!='.'}
    actual=set()
    for p in base.rglob('*'):
        name=p.relative_to(base).as_posix()
        check(not p.is_symlink(),'symlink in export')
        if p.is_dir():
            check(name in dirs,'unexpected directory: '+name)
        else:
            check(p.is_file(),'invalid entry: '+name)
            actual.add(name)
    check(actual==files|{'manifest.tsv'},'missing or extra files; regenerate legacy exports')
    manifest=base/'manifest.tsv'
    if expected is not None:
        check(digest(manifest)==expected,'untrusted manifest digest')
    body='file\tsha256\n'+''.join(f'{p}\t{digest(base/p)}\n' for p in sorted(files))
    check(manifest.read_bytes()==body.encode(),'manifest format or SHA-256 mismatch')
    meta=json.loads((base/'provenance.json').read_text())
    check(meta['mode'] in ('screen','evidence'),'invalid mode')
    check(meta==provenance(tests,meta['mode']),'settings or environment changed')
    counts=list(read(base/'counts.tsv'))
    check(len(counts)==len(tests),'count inventory')
    for rec,(t,(n,m)) in zip(counts,tests.items()):
        check(set(rec)=={'test','original_pool','expert','eligible','excluded_or_held'}
              and rec['test']==t and rec['original_pool']==str(n) and rec['expert']==str(m)
              and 0<=int(rec['eligible'])<=n
              and rec['excluded_or_held']==str(n-int(rec['eligible'])),'count mismatch')
    return {r['test']:int(r['eligible']) for r in counts}

def verify(base,t,sizes,tests=None):
    if tests is None:
        configured=json.loads((ROOT/'configs/study.json').read_text())['tests']
        tests=configured if configured.get(t)==sizes else {t:sizes}
    counts=check_manifest(base,tests)
    replay(base,{t:sizes},tests)
    n=_verify_views(base,t,sizes)
    check(counts[t]==n,'eligible count mismatch')
    return n

def verify_export(base,tests,expected=None):
    counts=check_manifest(base,tests,expected)
    replay(base,tests,tests)
    for t,sizes in tests.items():
        check(_verify_views(base,t,sizes)==counts[t],'eligible count mismatch: '+t)
    if tests==json.loads((ROOT/'configs/study.json').read_text())['tests']:
        from .release import audit
        audit(base,json.loads((base/'provenance.json').read_text())['mode']=='evidence')
    return counts

def replay(folder,selected,tests,baseline=ROOT):
    """Independently rebuild the expected records from pinned inputs, never from export fields."""
    from .audit import annotate
    from .release import check_baseline,screen
    cfg=json.loads((ROOT/'configs/study.json').read_text())
    full=tests==cfg['tests']
    if not full and baseline==ROOT:
        return  # small in-memory fixture, caller supplies the fixture root separately
    if full:check_baseline(baseline)
    use_evidence=json.loads((folder/'provenance.json').read_text())['mode']=='evidence'
    review=reviews() if use_evidence else {}
    if use_evidence:
        from .adjudicate import references,adjudicate
        check(review and os.environ.get('GA_EVIDENCE'),'set GA_EVIDENCE to the authorized evidence directory')
        archive=Path(os.environ['GA_EVIDENCE'])
        needed=set()
        for t,sizes in selected.items():
            for row in public_rows(snapshot(baseline,t,sizes,review),cfg):
                if row['role']=='expert' or row['split']=='hold':needed.add(row['CAS'])
        matches=references(archive,needed)
    for t,sizes in selected.items():
        expected=annotate(t,public_rows(snapshot(baseline,t,sizes,review),cfg),review)
        if use_evidence:adjudicate(archive,t,expected,matches)
        elif full:screen(expected,t)
        actual=read(folder/'data_validation_test_and_HTS'/t/'all_data.tsv')
        for a,b in zip(actual,expected,strict=True):
            check(a=={k:str(v) if v is not None else '' for k,v in b.items()},
                  'source or decision mismatch: '+b['measurement_id'])

def _verify_views(base,t,sizes):
    folder=base/'data/processed'/t
    public=base/'data_validation_test_and_HTS'/t
    rows=list(read(public/'all_data.tsv'))
    pool=list(read(folder/'cas_sev_use.tsv'))
    experts=list(read(folder/'validation_pubchem.tsv'))
    check(rows and {'measurement_id','eligible','role','compound_id','operator','mol_logp','quantitative_ready'} <= rows[0].keys(),
          'Legacy or incomplete input. Run python -m src.prep convert converted --baseline .')
    check(rows==pool+experts and experts==list(read(public/'validation_data.tsv')),'cross-view mismatch')
    check([len(pool),len(experts)]==sizes,'row balance')
    keys=set()
    used_cas=set()
    cas={r['CAS'] for r in experts}
    structures={r['canonical'] for r in experts}
    for i,r in enumerate(rows):
        from .usage import accepted_value
        accepted_value(r)
        role,num=('pool',i+1) if i<len(pool) else ('expert',i-len(pool)+1)
        check(r['measurement_id']==f'{t}/{role}/{num}' and r['role']==role and r['old_row']==str(num)
              and r['old_cas'].strip()==r['CAS'],'identity')
        check(r['eligible'] in ['0','1'] and not r['xlogp'],'schema')
        if r['canonical']:
            d=chemistry(r['CanonicalSmiles'])
            check(all(str(d[k])==r[k] for k in ('canonical','compound_id','inchikey','mol_logp','tpsa')),'structure')
        else: check(bool(r['flags']),'missing structure')
        if r['flags'] or r['operator']!='=': check(not r['severity'],'unresolved')
        if r['severity']:
            y=float(r['severity'])
            check(math.isfinite(y) and (t.startswith('07') or y in (0,1)),'range')
        check(r['status'] in ('A','B','C','D','E') and (role=='expert' or r['quantitative_ready']==r['eligible']),'status')
        check((r['status'] in ('A','B'))==(r['eligible']=='1'),'eligibility')
        if role=='expert':
            ready=r.get('evidence_class') in ('A','B')
            check(r['panel_member']=='1' and (r['quantitative_ready']=='1')==ready and bool(r['severity'])==ready,'expert evidence')
            if ready: check(r['severity']==r['original'] and r['operator']=='=' and int(r['source_count'])>0,'expert source')
        if r['eligible']=='1':
            check(role=='pool' and r['severity']==r['original'] and r['severity'] and not r['flags'] and r['CAS'] not in cas and
                  r['canonical'] not in structures and r['canonical'] not in keys and r['CAS'] not in used_cas,'overlap')
            keys.add(r['canonical'])
            used_cas.add(r['CAS'])
    return len(keys)

def convert(base,out,tests,evidence=None):
    cfg=json.loads((ROOT/'configs/study.json').read_text())
    full=tests==cfg['tests']
    if full:
        from .release import check_baseline
        check_baseline(base)
    if evidence is not None:
        from .adjudicate import references,adjudicate
        needed=set()
        for t,sizes in tests.items():
            for row in public_rows(snapshot(base,t,sizes,reviews()),json.loads((ROOT/'configs/study.json').read_text())):
                if row['role']=='expert' or row['split']=='hold':needed.add(row['CAS'])
        matches=references(evidence,needed)
    cfg=json.loads((ROOT/'configs/study.json').read_text())
    out.mkdir(exist_ok=False,parents=True)
    summary=[]
    review=reviews() if evidence is not None else {}
    if evidence is not None: check(len(review)==7,"review.tsv required for evidence mode")
    for t,sizes in tests.items():
        from .audit import annotate
        rows=annotate(t,public_rows(snapshot(base,t,sizes,review),cfg),review)
        if t=='1001':
            conflicts=[r for r in rows if r['role']=='pool' and r['CAS'] in ('79-06-1','59-05-2')]
            check(len(conflicts)==2 and all(r['split']=='excluded_expert' and not r['severity'] for r in conflicts),'1001 overlap')
        if evidence is not None:
            adjudicate(evidence,t,rows,matches)
        elif full:
            from .release import screen
            screen(rows,t)
        pool,expert=rows[:sizes[0]],rows[sizes[0]:]
        for name,view in [('data/processed/'+t+'/cas_sev_use',pool),
                          ('data/processed/'+t+'/validation_pubchem',expert),
                          ('data_validation_test_and_HTS/'+t+'/all_data',rows),
                          ('data_validation_test_and_HTS/'+t+'/validation_data',expert)]:
            save(out/(name+'.tsv'),view)
        n=_verify_views(out,t,sizes)
        summary.append(dict(test=t,original_pool=len(pool),expert=len(expert),eligible=n,excluded_or_held=len(pool)-n))
    if full:
        from .release import audit
        audit(out,evidence is not None)
    save(out/'counts.tsv',summary)
    (out/'provenance.json').write_text(json.dumps(provenance(tests,'evidence' if evidence is not None else 'screen'),sort_keys=True))
    save(out/'manifest.tsv',[dict(file=p.relative_to(out).as_posix(),sha256=digest(p))
        for p in sorted([*out.rglob('*.tsv'),out/'provenance.json'],key=lambda x:x.relative_to(out).as_posix())])
    check_manifest(out,tests)

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['convert','verify'])
    parser.add_argument('directory',type=Path)
    parser.add_argument('--baseline',type=Path)
    parser.add_argument('--evidence',type=Path)
    parser.add_argument('--manifest-sha256',help='trusted digest from conversion, verify only')
    a=parser.parse_args()
    tests=json.loads((ROOT/'configs/study.json').read_text())['tests']
    if a.action=='convert':
        if a.baseline is None: parser.error('provide --baseline with the unmodified public input tree')
        if a.manifest_sha256: parser.error('--manifest-sha256 is for verification')
        convert(a.baseline,a.directory,tests,a.evidence)
    else:
        for t,n in verify_export(a.directory,tests,a.manifest_sha256).items(): print(t,n)

    print('manifest SHA-256',digest(a.directory/'manifest.tsv'))

if __name__=='__main__': main()
