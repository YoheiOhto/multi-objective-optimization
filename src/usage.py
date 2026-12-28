"""Use separate evidence gates for structure and each endpoint type."""
from collections import defaultdict
from math import isfinite
from .core import check,cas_ok

def accepted_value(r,*,concordant=False):
    """The sole response gate. No approved endpoint replacements in this release."""
    check(not r.get('corrected_value') and not r.get('correction_id'),
          'No approved endpoint correction with matching provenance')
    expert=r['role']=='expert'
    if not concordant and str(r['quantitative_ready'])!='1':
        check(r['severity']=='','held outcome must be blank')
        return None
    if concordant:
        check(not expert and r['status']=='E' and r['primary_reason']=='same_structure'
              and not r['severity'] and r['split']=='hold','not a concordant candidate')
    elif expert:
        check(r.get('evidence_class') in ('A','B') and int(r['source_count'])>0,'unverified expert')
    else:
        check(r['status'] in ('A','B') and str(r['eligible'])=='1'
              and r['split']=='candidate' and not r['flags'],'inactive candidate')
    check(r['operator']=='=' and r['original']!='','censored or missing')
    y=float(r['original'])
    check(isfinite(y) and (r['measurement_id'].startswith('07') or y in (0,1)),'invalid response')
    check(concordant or float(r['severity'])==y,'unapproved label change')
    return y


def permissions(r):
    expert=r['role']=='expert'
    test=r['measurement_id'].split('/')[0]
    binary=not test.startswith('07')
    identity=bool(r['canonical'] and r['compound_id'] and r['inchikey'])
    structure=identity and r.get('evidence_class')!='E'
    try:
        props=isfinite(float(r['mol_logp'])) and 0<=float(r['tpsa'])<float('inf')
    except (KeyError,ValueError,TypeError):
        props=False
    source=r.get('evidence_class') in ('A','B')
    ready=structure and r['operator']=='=' and str(r['quantitative_ready'])=='1' and (
        source if expert else str(r['eligible'])=='1')
    value=accepted_value(r) if ready else None
    return dict(panel_membership=expert,structure_eligible=structure,
                descriptor_eligible=structure and props,overlap_check_eligible=bool(identity or r['CAS']),
                binary_label_eligible=ready and binary and value in (0.,1.),
                quantitative_value_eligible=ready and not binary and isfinite(value),
                database_verified=expert and r.get('evidence_class')=='B',
                primary_source_verified=expert and r.get('evidence_class')=='A')

def assessment(rows,usage,*,allow_subset=False):
    """Return IDs for a declared use. Never silently shorten a panel."""
    check(usage in ('structure_eligible','descriptor_eligible','binary_label_eligible',
                    'quantitative_value_eligible','overlap_check_eligible'),'unknown usage')
    good=[r['measurement_id'] for r in rows if permissions(r)[usage]]
    missing=len(rows)-len(good)
    reason='no_eligible_records' if not good else 'incomplete_panel' if missing and not allow_subset else ''
    return dict(status='unavailable' if reason else 'ready',reason=reason,eligible_ids=good,
                excluded=missing,value=None)

def units(rows,*,include_concordant=False):
    """One selectable structure, all measurements. No representative measurement is inferred."""
    grouped=defaultdict(list)
    rows=list(rows)
    check(len({r['measurement_id'] for r in rows})==len(rows),'duplicate measurement')
    excluded={(r['measurement_id'].split('/')[0],k,r[k]) for r in rows if r['role']=='expert'
              for k in ('CAS','canonical') if r[k]}
    for r in rows:
        if r['role']=='pool':
            key=r['measurement_id'].split('/')[0]+'/'+r['compound_id']
            check(r.get('structure_group',key)==key,'structure group mismatch')
            grouped[key].append(r)
    for key,group in sorted(grouped.items()):
        chosen=[r for r in group if str(r['eligible'])=='1']
        check(len(chosen)<=1,'multiple active measurements')
        if chosen:
            check(len(group)==1 or all(r.get('decision')=='same_measurement' for r in group),'unreviewed duplicate')
            value=accepted_value(chosen[0])
            check(value is not None,'held candidate')
        elif include_concordant and len(group)>1 and all(
              r['primary_reason']=='same_structure' and r.get('decision')=='distinct_or_unverified_samples'
              and r['operator']=='=' and r['canonical'] and
              set(r['flags'].split(','))<={'duplicate_canonical','duplicate_cas'} for r in group):
            check(len({r['unit'] for r in group})==1,'different units')
            values={accepted_value(r,concordant=True) for r in group}
            if len(values)!=1: continue
            value=values.pop()
        else: continue
        check(isfinite(value) and len({r['compound_id'] for r in group})==1,'structure/value')
        check(len({r['canonical'] for r in group})==1 and all(cas_ok(r['CAS']) for r in group),'CAS or structure')
        check(not any((key.split('/')[0],k,r[k]) in excluded for r in group for k in ('CAS','canonical')),'expert overlap')
        yield dict(unit_id=key,condition_status='not_proven_equivalent' if not chosen else 'single_record',measurement_ids=sorted(r['measurement_id'] for r in group),
                   canonical=group[0]['canonical'],value=value,alternative=not bool(chosen))

def select_units(rows,size,seed,*,include_concordant=False):
    """Opt-in synthetic or future selection. Each unit is drawn at most once."""
    from random import Random
    population=list(units(rows,include_concordant=include_concordant))
    check(0<size<=len(population),'size')
    return Random(seed).sample(population,size)
