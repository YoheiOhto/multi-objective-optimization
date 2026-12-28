"""Adjudication metadata for the input tables. Does not fit or score models."""
from collections import Counter,defaultdict
import re, math
from rdkit import Chem
from .core import cas_ok,check,chemistry

REASONS='expert_cas expert_smiles expert_canonical expert_inchi expert_morgan same_structure conflicting_structure_label invalid_cas date_string invalid_smiles multicomponent stereo_variant stereo_specified missing_descriptor missing_label pending_source other'.split()

def date_text(value):
    if cas_ok(value): return False
    from datetime import date
    m=re.fullmatch(r'((?:19|20)\d\d)([-/])(\d{1,2})\2(\d{1,2})',value)
    if not m: return False
    try: date(*map(int,m.group(1,3,4)))
    except ValueError: return False
    return True

def annotate(test,rows,review_table=None):
    by=defaultdict(list)
    exp=defaultdict(set)
    nostereo=defaultdict(set)
    reviews_by_id=review_table or {}
    for r in rows:
        c=r['canonical']
        if c:
            by[c].append(r)
            m=Chem.MolFromSmiles(c)
            # Remove stereochemistry, retain isotopes, charges and disconnected fragments.
            Chem.RemoveStereochemistry(m)
            base=Chem.MolToSmiles(m)
            nostereo[base].add(c)
            r['_base']=base
        if r['role']=='expert':
            for k in ('CAS','CanonicalSmiles','canonical','inchikey'):
                if r[k]: exp[k].add(r[k])
    for r in rows:
        c=r['canonical']
        grp=by[c] if c else []
        reasons=[]
        def flag(key,condition):
            if condition: reasons.append(key)
        pool=r['role']=='pool'
        if pool:
            for k,name in zip(('CAS','CanonicalSmiles','canonical','inchikey'),REASONS):
                flag(name,r[k] in exp[k])
            flag('expert_morgan',str(r['fingerprint_overlap'])=='1')
        peers=[a for a in grp if a['role']==r['role']]
        flag('same_structure',len(peers)>1)
        labels={float(a['original']) for a in grp if a['original'] and 'value' not in a['flags']}
        flag('conflicting_structure_label',len(labels)>1)
        flag('invalid_cas',not cas_ok(r['CAS']))
        flag('date_string',date_text(r['CAS']))
        flag('invalid_smiles',not c)
        flag('multicomponent','.' in c)
        flag('stereo_variant',len(nostereo[r.pop('_base','')])>1)
        flag('stereo_specified',bool(set('@/\\')&set(c)))
        flag('missing_descriptor',any(str(r[k])=='' or not math.isfinite(float(r[k])) for k in ('tpsa','mol_logp')))
        flag('missing_label',not r['original'] or 'value' in r['flags'])
        flag('pending_source',not pool or 'invalid_cas' in reasons or 'conflicting_structure_label' in reasons)
        review=reviews_by_id.get((test,str(r['old_row'])),{}) if not pool else {}
        check(not review or (review['cas']==r['CAS'] and review['reference']==r['reference'] and
              (review['operator'] or '=')==r['operator'] and review['pc10']==r['pc10'] and review['pc50']==r['pc50']),'priority')
        blocked=pool and str(r['eligible'])=='0'
        if not pool:
            primary='pending_source'
            status='E' if review.get('reason')=='endpoint_pending' else 'D'
        elif not blocked:
            primary='accepted'
            status='B' if r['old_cas']!=r['CAS'] or (r['legacy_tpsa'] and r['legacy_tpsa']!='###' and float(r['legacy_tpsa'])<0) else 'A'
        else:
            primary=next((k for k in ('expert_cas','expert_canonical','invalid_smiles','missing_descriptor',
                'missing_label','date_string','invalid_cas','conflicting_structure_label','same_structure') if k in reasons),'other')
            if primary=='other': reasons.append(primary)
            if primary in ('expert_cas','expert_canonical','invalid_smiles'): status='C'
            elif primary in ('same_structure','conflicting_structure_label'): status='E'
            elif primary=='other' and not r['flags']: status='F'
            else: status='D'
        r.update(status=status,primary_reason=primary,observations='|'.join(reasons),
                 quantitative_ready=int(pool and not blocked),panel_member=int(not pool),
                 source_certified=0,source_table_checked=int(bool(review)))
        if not pool or blocked:
            r['severity']=''
        check(status!='F','unexplained exclusion '+r['measurement_id'])
    return rows

def summary(test,rows):
    held=[r for r in rows if r['role']=='pool' and str(r['eligible'])=='0']
    reasons=Counter(k for r in held for k in r['observations'].split('|') if k)
    primary=Counter(r['primary_reason'] for r in held)
    return [dict(test=test,reason=k,primary=primary[k],observed=reasons[k]) for k in REASONS]
