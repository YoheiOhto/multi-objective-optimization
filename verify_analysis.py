"""No external inputs. Synthetic arrays and fixed predictors only."""
from pathlib import Path
from tempfile import TemporaryDirectory
from src.research import *
from src.core import ROOT,build
from src.prep import record
from src.adjudicate import resolve_group, classify
from src.study import search
from sklearn.base import ClassifierMixin,BaseEstimator

class Fixed(ClassifierMixin,BaseEstimator):
    def __init__(self,random_state=None,n_jobs=1,p=.5):
        self.random_state=random_state
        self.n_jobs=n_jobs
        self.p=p
    def fit(self,x,y):
        self.classes_=np.array([0,1])
        return self
    def predict(self,x):return np.zeros(len(x),dtype=int)
    def predict_proba(self,x):return np.tile([1-self.p,self.p],(len(x),1))

def verify_optional(tmp):
    records=[dict(canonical='C',original='1',measurement_id=str(i),old_row=i,split='hold',flags='duplicate_canonical') for i in (4,2)]
    ref=dict(sample='a',record='s',endpoint='e',assay='method',file='m5dat.tsv',line=6,value='1')
    assert resolve_group(records,{'2':[ref],'4':[ref]})=='2'
    assert resolve_group(records,{'2':[ref],'4':[dict(ref,line=7)]}) is None
    signals=['C','CC','CCC','CCCC','CCCCC','CCCCCC','CCCCCCC','CCCCCCCC','O']
    rows=[]
    for i,s in enumerate(signals):
        c=f'{100+i}-00-'
        c+=str(sum(j*int(v) for j,v in enumerate(c.replace('-','')[::-1],1))%10)
        rows.append(record('demo','expert' if s=='O' else 'pool',i+1,[c,str((i//2)%2),s],{}))
    cfg=json.loads((ROOT/'configs/study.json').read_text())
    cfg.update(design='complement',population=4,generations=1)
    table,m=build(rows,cfg,tmp/'fixture')
    from src.study import bind
    bind(cfg,tmp/'fixture',list(read(tmp/'fixture'/'lookup/index.tsv')),'demo','mock')
    search(m,8,3,True,cfg,tmp/'panels')
    evaluate_generations(tmp/'fixture',tmp/'panels/history.jsonl','demo','mock',{},tmp/'generations',Fixed)
    assert len((tmp/'generations/scores.jsonl').read_text().splitlines())==8
    best=optuna_search(tmp/'fixture',[rows[-1]['id']],{'p':('categorical',[[.25,.5]])},'accuracy','maximize',2,2,42,tmp/'params.json',Fixed)
    assert best['p'] in (.25,.5)
    assert group_statistics([1,2,3],[1,2,3],'welch')['cohens_d']==0
    distributions({'demo':[1,2,3]},tmp/'synthetic.png',bins=3,unit='demo')
    assert (tmp/'synthetic.png').stat().st_size>0
    assert labels(tmp/'fixture/processed/master.tsv','role')['pool']==8
    print('PASS fixed model, Optuna, groups, generation IDs, synthetic statistics and density')

if __name__=='__main__':
    with TemporaryDirectory() as d:verify_optional(Path(d))
