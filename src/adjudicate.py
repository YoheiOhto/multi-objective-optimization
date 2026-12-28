"""Link archived measurements to exact source keys without voting across studies."""
from collections import defaultdict, Counter
import csv, json, math
from .core import check,read,save
from .evidence import ice
from .inputs import toxcast_sources
from .prep import lines

def references(base,needed):
    data=base/'data'
    matches=defaultdict(list)
    for kind,file,col in [('07','Acute_Oral_Toxicity.xlsx','G'),('10','DART.xlsx','F')]:
        columns={}
        for line,cas,d in ice(data/'raw'/file,col):
            if cas=='CASRN':
                columns={v.strip():k for k,v in d.items() if v}
                continue
            if cas not in needed: continue
            def val(name): return d.get(columns.get(name),'').strip()
            crit=val('Critical Effect')
            y=val('Response') if kind=='07' else {'Yes':'1','No':'0'}.get(crit,'')
            matches[kind,cas].append(dict(file=file,line=line,sample=val('DTXSID'),record=val('Record ID'),study=val('Study ID'),material=val('Mixture'),formulation=val('Formulation ID'),
                endpoint=val('Endpoint'),assay=val('Assay'),value=y,unit=val('Response Unit'),
                modifier=val('Response Modifier'),species=val('Species'),route=val('Route'),
                reference=val('Reference'),critical=crit))
    path=data/'processed/toxcast/m5dat.tsv'
    with path.open(encoding='utf-8-sig',newline='') as stream:
        rows=csv.reader(stream,delimiter='\t')
        fields=next(rows)
        check(set('casn aenm aeid spid m5id hitc dsstox_substance_id nconc conc_unit'.split())<=set(fields),'ToxCast schema')
        endpoints={}
        ci,ai=fields.index('casn'),fields.index('aenm')
        for i,row in enumerate(rows,2):
            if not row or row[ci].strip() not in needed or 'TOX21' not in row[ai]:continue
            check(len(row)==len(fields),'ToxCast row length')
            r=dict(zip(fields,row))
            check(r['aeid'].isdigit() and endpoints.setdefault(r['aeid'],r['aenm'])==r['aenm'],'AEID mapping')
            for rec in ('ERa','ERb','AR'):
                if '_'+rec+'_' not in row[ai]: continue
                for direction,word in [('ago','Agonist'),('anta','Antagonist')]:
                    if word not in row[ai]:continue
                    k=rec+'_'+direction
                    matches[k,row[ci].strip()].append(dict(file='m5dat.tsv',line=i,sample=r['spid'],record=r['m5id'],
                        endpoint=r['aeid'],assay=row[ai],value=r['hitc'],unit=r.get('conc_unit',''),direction=k,
                        dsstox=r.get('dsstox_substance_id',''),modifier='',nconc=r.get('nconc',''),
                        max_mean_conc=r.get('max_mean_conc',''),max_med_conc=r.get('max_med_conc','')))
    return matches

def numeric(s):
    try:
        x=float(s)
        return x if math.isfinite(x) else None
    except (TypeError,ValueError):return None

def resolve_group(rows,links):
    """Only collapse proven repetitions of a single measured sample."""
    if any(r['split']=='excluded_expert' for r in rows):return None
    if len({(r['canonical'],numeric(r['original'])) for r in rows})!=1:return None
    ids=set()
    for r in rows:
        records=links[r['measurement_id']]
        if len(records)!=1:return None
        a=records[0]
        if not all(a.get(k) for k in ('sample','record','endpoint','assay','file','line')):return None
        if a['file']!='m5dat.tsv' and not a.get('reference'):return None
        if a.get('modifier') or numeric(a['value']) is None or numeric(a['value'])!=numeric(r['original']):return None
        if set(r['flags'].split(','))-{'duplicate_canonical','duplicate_cas',''}:return None
        ids.add(tuple(a[k] for k in ('file','line','sample','record','endpoint','assay')))
    if len(ids)!=1:return None
    return min(rows,key=lambda r:int(r['old_row']))['measurement_id']

def classify(test,r,refs,linked):
    flags=set(r['flags'].split(','))
    if r['operator'] in ('>','<','>=','<='):return 'D','censored'
    if flags & {'sample_review','cas','structure','duplicate_canonical'}:return 'E','sample_or_structure'
    if flags & {'source_review','endpoint_pending','sample_conditions_pending','conflict_canonical','conflict_cas','value'}:return 'F','value_or_endpoint_conflict'
    if not linked or not refs:return 'C','no_unambiguous_database_link'
    vals={numeric(x['value']) for x in refs}
    if None in vals:return 'C','incomplete_source'
    if vals!={numeric(r['original'])}:return 'F','heterogeneous_or_discordant_measurements'
    if test.startswith('09'):
        if test=='0907':return 'C','proxy_requires_author_confirmation'
        if any(not all(x.get(k) for k in ['record','sample','endpoint','dsstox','assay']) for x in refs):return 'C','missing_sample_metadata'
        if any(x.get('direction') not in toxcast_sources(test) or not x['endpoint'].isdigit()
               or not x.get('unit') or not (numeric(x.get('nconc')) or 0)>0 for x in refs):
            return 'C','incomplete_exposure_or_endpoint'
        if len({x['dsstox'] for x in refs})!=1:return 'E','multiple_substances'
        if not vals<={0.,1.}:return 'F','nonbinary_call'
        return 'B','concordant_archived_toxcast_hit_calls'
    if test.startswith('07'):
        for x in refs:
            species=x['species'].strip().lower()
            if (not species or not x.get('sample') or not x.get('record') or x['modifier']
                or x['unit'].lower()!='mg/kg' or x['endpoint']!='LD50'
                or x['assay'].strip().lower()!=species+' acute oral toxicity'
                or x['route'].lower() not in ('','oral','gavage','oral gavage')
                or x.get('formulation') or x.get('material')!='Chemical'):
                return 'C','unverified_ld50_conditions'
        if len({x['sample'] for x in refs})!=1:return 'E','multiple_materials'
        if len({(x['species'],x['assay']) for x in refs})!=1:return 'C','different_conditions'
        return 'B','archived_acute_oral_ld50'
    return 'C','dart_critical_effect_requires_endpoint_review'

def adjudicate(base,test,rows,matches):
    p=base/'data/processed'/test
    raw={a[0].strip() for a in csv.reader((base/'data/raw/validation_test_cas'/(test+'.csv')).open(encoding='utf-8-sig')) if a}
    manual={a[0].strip() for a in lines(p/'cas_not_in_whole.tsv') if a}
    whole=defaultdict(set)
    for a in lines(p/'cas_sev.tsv'):
        if len(a)>1: whole[a[0].strip()].add(numeric(a[1]))
    original=list(lines(p/'validation.tsv'))
    structures=defaultdict(set)
    for r in rows:structures[r['CAS']].add(r['canonical'])
    keys=toxcast_sources(test) if test.startswith('09') else [test[:2]]
    groups=defaultdict(list)
    links={}
    for r in rows:
        mid=r['measurement_id']
        r.update(evidence_class='',decision='',source_count='',representative='',structure_group=test+'/'+r['compound_id'])
        if r['role']=='pool' and r['status']!='E':continue
        refs=[a for k in keys for a in matches[k,r['CAS']]]
        links[mid]=refs
        r['source_count']=len(refs)
        if r['role']=='pool':
            groups[r['structure_group']].append(r)
            continue
        cas=r['CAS']
        prior=original[int(r['old_row'])-1]
        linked=(cas in raw and cas not in manual and prior[0].strip()==cas and len(structures[cas])==1
                and numeric(prior[1])==numeric(r['original']) and whole[cas]=={numeric(r['original'])})
        category,reason=classify(test,r,refs,linked)
        ok=category in ('A','B')
        r.update(evidence_class=category,decision=reason,quantitative_ready=int(ok),severity=r['original'] if ok else '',
                 source_status='verified_database_endpoint' if ok else 'restricted',source_certified=int(category=='A'))
        if ok:r['unit']='mg/kg' if test.startswith('07') else 'binary'
    for group in groups.values():
        rep=resolve_group(group,links) if len(group)>1 else None
        for r in group:
            r['representative']=rep or ''
            if rep==r['measurement_id']:
                r.update(eligible=1,status='B',flags='',severity=r['original'],quantitative_ready=1,
                         split='candidate',primary_reason='confirmed_representative',decision='same_measurement')
            elif rep:
                r.update(status='C',primary_reason='repeated_record',decision='same_measurement')
            else:
                r['decision']='different_labels' if 'conflicting_structure_label' in r['observations'] else 'distinct_or_unverified_samples'
    return groups,links
