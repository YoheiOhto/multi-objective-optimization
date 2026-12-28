"""Use separate evidence gates for structure and each endpoint type."""
from collections import defaultdict
from math import isfinite
from .core import check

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
    try: value=float(r['severity'])
    except (ValueError,TypeError): value=float('nan')
    return dict(panel_membership=expert,structure_eligible=structure,
                descriptor_eligible=structure and props,overlap_check_eligible=bool(identity or r['CAS']),
                binary_label_eligible=ready and binary and value in (0.,1.),
                quantitative_value_eligible=ready and not binary and isfinite(value),
                source_verified=source)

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
    for r in rows:
        if r['role']=='pool':
            grouped[r.get('structure_group') or (r['measurement_id'].split('/')[0]+'/'+r['compound_id'])].append(r)
    for key,group in sorted(grouped.items()):
        chosen=[r for r in group if str(r['eligible'])=='1']
        check(len(chosen)<=1,'multiple active measurements')
        if chosen:
            value=float(chosen[0]['severity'])
        elif include_concordant and len(group)>1 and all(
              r['primary_reason']=='same_structure' and r.get('decision')=='distinct_or_unverified_samples'
              and r['operator']=='=' and r['canonical'] and
              set(r['flags'].split(','))<={'duplicate_canonical','duplicate_cas'} for r in group):
            values={float(r['original']) for r in group}
            if len(values)!=1: continue
            value=values.pop()
        else: continue
        check(isfinite(value) and len({r['compound_id'] for r in group})==1,'structure/value')
        yield dict(unit_id=key,measurement_ids=sorted(r['measurement_id'] for r in group),
                   canonical=group[0]['canonical'],value=value,alternative=not bool(chosen))

def select_units(rows,size,seed,*,include_concordant=False):
    """Opt-in synthetic or future selection. Each unit is drawn at most once."""
    from random import Random
    population=list(units(rows,include_concordant=include_concordant))
    check(0<size<=len(population),'size')
    return Random(seed).sample(population,size)
