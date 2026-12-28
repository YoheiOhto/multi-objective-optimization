"""Offline checks for Notes S2–S5. No study inputs or estimator fitting."""
from pathlib import Path
from tempfile import TemporaryDirectory
import math
import numpy as np
from src.inputs import config
from src.study import fitness, Panel, representative, evaluate, Fitness
from src.si import SPACE, OBJECTIVE, options_for
from src.core import digest

def rejects(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError('Invalid input accepted')

def verify(tmp):
    cfg=config()
    assert [cfg[k] for k in ('population','generations','crossover','mutation')]==[100,1000,.8,.2]
    assert cfg['normalization']=='robust_only' and Fitness.weights==(-1,1,1)
    m=np.array([[1,.25],[.25,1]])
    def score(values,binary=False):
        return fitness([0,1],(m,m,np.array(values)),binary)
    assert np.allclose(score([10,100]),[.25,.25,1/3])
    assert np.isclose(score([0,1],True)[2],-math.log(2))
    for v in ([1,1],[.1,10],[0,1],[-1,2]):
        rejects(lambda:score(v))
    a,b=Panel([0,1]),Panel([0,2])
    a.fitness.values=(1,1,1)
    b.fitness.values=(2,10,1)
    assert representative([a,b],cfg['representative_weights'])[0]==(1,b)
    assert len(SPACE)==7 and OBJECTIVE=='reg:squarederror'
    path=tmp/'manifest.tsv'
    path.write_text('synthetic')
    best={k:v[1][0] for k,v in SPACE.items()}
    record=dict(input=digest(path),best=best,evaluation_ids=['a'],objective=OBJECTIVE)
    assert options_for(record,['a'],tmp,42)['objective']==OBJECTIVE
    rejects(lambda:options_for(record,['b'],tmp,42))
    rejects(lambda:options_for(record|dict(best=best|dict(learning_rate=10)),['a'],tmp,42))
    class Scores:
        def predict(self,x):
            return [1.1,1.2,-.1,-.2]
    rows=[dict(value=y,id=i,morgan='01') for i,y in enumerate([0,1,1,0])]
    result=evaluate(Scores(),rows,'synthetic',tmp/'scores',True,regression_scores=True)
    assert result['auc']==.75 and result['accuracy']==.5
    print('PASS S2-S5')

if __name__=='__main__':
    with TemporaryDirectory() as folder:
        verify(Path(folder))
