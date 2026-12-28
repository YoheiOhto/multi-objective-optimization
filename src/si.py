"""Supplementary Note S5. Keep the tuning record tied to the held-out list."""
from pathlib import Path
import math
from .core import check, digest

SPACE = {
    'max_depth': ('int', [3,12]),
    'learning_rate': ('float', [.01,.2]),
    'n_estimators': ('int', [50,1000]),
    'subsample': ('float', [.6,1.]),
    'colsample_bytree': ('float', [.6,1.]),
    'gamma': ('float', [0.,1.]),
    'min_child_weight': ('int', [1,10]),
}
OBJECTIVE = 'reg:squarederror'

def options_for(record, ids, folder, seed):
    check(record.get('objective')==OBJECTIVE and record.get('input')==digest(Path(folder)/'manifest.tsv')
          and sorted(record.get('evaluation_ids',[]))==sorted(ids),'S5 split or input mismatch')
    best=record['best']
    check(set(best)==set(SPACE),'S5 parameters')
    for key,(kind,(lo,hi)) in SPACE.items():
        v=best[key]
        check(type(v) in (int,float) and math.isfinite(v) and lo<=v<=hi
              and (kind!='int' or type(v) is int),'S5 range: '+key)
    return dict(best, objective=OBJECTIVE,random_state=seed,n_jobs=1)
