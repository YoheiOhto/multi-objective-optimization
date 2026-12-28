"""Tiny offline synthetic preflight."""
from tempfile import TemporaryDirectory
from pathlib import Path
from src.prep import record,reviews,snapshot,convert,verify as verify_views
from src.core import *
from src.study import *
import xgboost, deap, rdkit
from importlib.metadata import version

def reject(f):
    try: f()
    except (ValueError,FileExistsError): return
    raise AssertionError('unsafe input accepted')

class Mock:
    classes_=[0,1]
    def predict_proba(self,x):
        return [[1-p,p] for p in [.55,.65][:len(x)]]
    def predict(self,x):
        return np.zeros(len(x))

def verify(path):
    cfg=json.loads((ROOT/'configs/study.json').read_text())
    assert len(cfg['tests'])==13 and len(reviews()) in (0,7)
    cfg.update(population=4,generations=2,block=2)
    from src.audit import date_text
    assert not date_text('1190-76-7') and date_text('1979/6/1') and not date_text('2023/02/30')
    assert cas_ok('79-06-1') and not cas_ok('79-06-2') and not cas_ok('1979/6/1')
    data=['C','CC','CCC','CO','CCO','CCN','CCl','O','CCO','OCC','N']
    rows=[]
    for i,s in enumerate(data):
        cas=f'{100+i}-00-'
        cas+=str(sum(j*int(c) for j,c in enumerate(cas.replace('-','')[::-1],1))%10)
        r=record('demo','expert' if i in [7,10] else 'pool',i+1,[cas,str(i%2),s],{})
        r['old_test']=i in (5,6)
        rows.append(r)
    rows[10]['operator']='>'
    table,m=build(rows,cfg,path/'demo')
    assert table[7]['tpsa']>0 and table[7]['mol_logp']<0 and table[10]['value']==''
    assert table[8]['split']==table[9]['split']=='hold'
    from src.workflow import load_inputs,figure5_input
    assert len(table[0]['morgan'])==2048
    assert load_inputs(path/'demo')[1][0]['ga']
    assert all(digest(path/'demo'/r['file'])==r['sha256'] for r in read(path/'demo/manifest.tsv'))
    reject(lambda:build(rows,cfg,path/'demo'))
    reject(lambda:Panel([1,1]))
    reject(lambda:lookup([table[0]|{'tpsa':-1}]+table[1:],path/'negative',cfg))
    reject(lambda:lookup([table[0]|{'mol_logp':float('nan')}]+table[1:],path/'missing',cfg))
    reject(lambda:prepare([rows[0],rows[0]],cfg))
    train,test=partition(table,[table[i]['id'] for i in (6,5)],'independent')
    assert len(train)==4 and len(test)==2
    assert not {r['canonical'] for r in train}&{r['canonical'] for r in test}
    a,b=Panel([0,1]),Panel([0,2])
    a.fitness.values=(0,2,1)
    b.fitness.values=(1,1,0)
    assert front([b,a])==[a]
    from src.study import bind
    bind(cfg,path/'demo',list(read(path/'demo'/'lookup/index.tsv')),'demo','mock')
    fronts=[search(m,len(train),2,True,cfg,path/name) for name in ['a','b']]
    assert digest(path/'a/history.jsonl')==digest(path/'b/history.jsonl')
    figure4_plan(representative(fronts[0],[1,1,1]),[r['id'] for r in train],path/'a/checkpoint.json',path/'figure_input.tsv')
    assert evaluate(Mock(),test[::-1],'ab',path/'binary',True)['auc']==1.
    assert evaluate(Mock(),test[:1],'ac',path/'single',True)['auc'] is None
    assert evaluate(Mock(),test,'ad',path/'continuous',False)==dict(mse=.5,rmse=math.sqrt(.5))
    d=[dict(run='a',test='demo',generation=i,position=0,members=[1,2],distance=i) for i in range(2)]
    for row in d:
        row.update(source='toy',config_hash='config',lookup_sha256='lookup',
                   occurrence_id=fingerprint(['toy','a','demo',row['generation'],0,[1,2]]))
    s=[dict(r,score=r['generation']) for r in reversed(d)]
    assert all(r['distance']==r['score'] for r in paired(d,s,1,42))
    reject(lambda:paired(d,s[:1],1,42))
    from src.inputs import toxcast_sources
    assert toxcast_sources('0907')==['ERa_ago','ERa_anta']
    assert figure5_input(d,s,1,42,path/'matched.tsv')['selected']==1
    assert figure5_input(d,[s[0],s[1]|dict(score=None,reason='single_class')],2,42,path/'miss.tsv')['missing']==1
    if reviews(): assert reviews()['0702','49']['reference']=='400'
    assert chemistry('')=={}
    fixture=path/'fixture'
    def put(file,body):
        f=fixture/file
        f.parent.mkdir(parents=True,exist_ok=True)
        f.write_text(body)
    t='0907'
    prefix='data/processed/'+t+'/'
    old='data/result/'+t+'/GA_241219_1/toxpred_42/'
    view='data_validation_test_and_HTS/'+t+'/'
    h='CAS\tseverity\tCanonicalSmiles\txlogp\ttpsa\n'
    c='74-82-8\t0\tC\n'
    e='7732-18-5\t1\tO\t1\t2\n'
    put(prefix+'cas_sev_use.tsv',c)
    put(prefix+'validation_pubchem.tsv',e)
    put(prefix+'cas_sev.tsv',c)
    put(prefix+'validation.tsv',e)
    put(prefix+'cas_not_in_whole.tsv','')
    put(old+'train.tsv',c)
    put(old+'test.tsv','')
    put(view+'all_data.tsv',h+c.rstrip()+'\t0\t1\n'+e)
    put(view+'validation_data.tsv',h+e)
    put('data/raw/validation_test_cas/0907.csv','7732-18-5\n')
    mock=snapshot(fixture,t,[1,1],reviews())
    assert mock[1]['raw_cas']=='7732-18-5'
    convert(fixture,path/'views',{t:[1,1]})
    assert verify_views(path/'views',t,[1,1])==1
    from src.prep import verify_export
    base=path/'views'
    spec={t:[1,1]}
    manifest=base/'manifest.tsv'
    pin=digest(manifest)
    assert verify_export(base,spec,pin)=={t:1}
    reject(lambda:verify_export(base,spec,'0'*64))
    def changed(file,content):
        old=file.read_bytes()
        assert content!=old
        try:
            file.write_bytes(content)
            reject(lambda:verify_export(base,spec))
        finally: file.write_bytes(old)
    table_path=base/view/'all_data.tsv'
    lines=table_path.read_bytes().splitlines(keepends=True)
    changed(table_path,b''.join([lines[0],lines[2],lines[1]]))
    for field in ('mol_logp','tpsa','severity','quantitative_ready','eligible','panel_member'):
        fields=lines[1].split(b'\t')
        fields[lines[0].strip().decode().split('\t').index(field)]=b'999'
        changed(table_path,lines[0]+b'\t'.join(fields)+lines[2])
    counts=base/'counts.tsv'
    changed(counts,counts.read_bytes()+b'\n')
    raw=manifest.read_bytes()
    for bad in (b'',raw+raw.splitlines(keepends=True)[1],raw.replace(b'counts.tsv',b'../x'),raw[:-4]):
        changed(manifest,bad)
    extra=base/'unexpected.bin'
    with TemporaryDirectory() as tmpdir:
        moved=Path(tmpdir)/'counts.tsv'
        counts.rename(moved)
        try: reject(lambda:verify_export(base,spec))
        finally: moved.rename(counts)
        extra.write_bytes(b'unexpected')
        try: reject(lambda:verify_export(base,spec))
        finally: extra.rename(Path(tmpdir)/'extra')
    assert verify_export(base,spec,pin)=={t:1}
    from src.release import screen
    from src.analysis import generations
    from src.usage import accepted_value, assessment, units
    from src.prep import replay
    from src.analysis import statistics
    active=next(read(table_path))
    assert accepted_value(active)==0
    from src.prep import public_rows
    from src.audit import annotate
    overlap=annotate(t,public_rows([mock[0],dict(mock[0],role='expert',id=t+'/expert/1')],cfg))
    assert overlap[0]['split']=='excluded_expert' and overlap[0]['original']=='0'
    assert overlap[0]['severity']=='' and accepted_value(overlap[0]) is None
    for mutation in [dict(original='1'),dict(severity='1'),dict(status='B',severity='1'),
                     dict(corrected_value='1'),dict(eligible='0'),dict(flags='conflict_canonical'),
                     dict(original='',severity='0')]:
        reject(lambda:accepted_value(active|mutation))
    for invalid in ['2','-1','inf','nan']:
        reject(lambda:accepted_value(active|dict(original=invalid,severity=invalid)))
    for invalid in ['-inf','nan']:
        reject(lambda:accepted_value(active|dict(measurement_id='0701/pool/1',original=invalid,severity=invalid)))
    held=active|dict(split='hold',quantitative_ready='0',status='E',severity='',eligible='1')
    reject(lambda:list(units([held])))
    pair=[base/prefix/'cas_sev_use.tsv',table_path]
    for change in [dict(severity='1'),dict(original='1'),dict(original='1',severity='1'),
                   dict(old_row='2'),dict(old_cas='74-84-0',CAS='74-84-0'),dict(CanonicalSmiles='CC')]:
        backups={p:p.read_bytes() for p in pair+[manifest]}
        try:
            for p in pair:
                items=list(read(p))
                items[0].update(change)
                with p.open('w',newline='') as fh:
                    writer=csv.DictWriter(fh,fieldnames=list(items[0]),delimiter='\t')
                    writer.writeheader()
                    writer.writerows(items)
            manifest.write_bytes(('file\tsha256\n'+''.join(r['file']+'\t'+digest(base/r['file'])+'\n' for r in read(manifest))).encode())
            reject(lambda:replay(base,spec,spec,fixture))
        finally:
            for p,raw in backups.items():p.write_bytes(raw)
    def corr(x,y,method='spearman'):
        return statistics([dict(distance=a,score=b) for a,b in zip(x,y)],method,'occurrences')
    assert corr(['1','2','10'],['1','2','3'])['statistic']==1
    assert corr(['10','2','1'],['1','2','3'])['statistic']==-1
    assert corr(['1e2','-2','-1'],['3','1','2'])['statistic']==1
    assert math.isclose(corr([1,1,2],[1,1,2])['statistic'],1)
    assert corr([1,1],[1,2])['reason']=='constant'
    assert corr([1],[2])['statistic'] is None
    for bad in ('','nan','inf'):reject(lambda:corr([bad,1],[1,2]))
    for bad in ('seed','lookup_sha256','index_sha256','input_manifest'):
        cp=path/'a/checkpoint.json'
        before=cp.read_bytes()
        try:
            body=json.loads(before)
            body['config'][bad]='different'
            cp.write_text(json.dumps(body))
            reject(lambda:generations(path/'demo',path/'a/history.jsonl','demo','mock',lambda ids:{},path/'invalid'))
        finally:cp.write_bytes(before)
    reject(lambda:generations(path/'demo',path/'a/history.jsonl','other','mock',lambda ids:{},path/'invalid'))
    reject(lambda:partition(table,[test[0]['id']],'independent'))
    reject(lambda:partition(table,[test[0]['id']]*2,'independent'))
    reject(lambda:partition(table,['missing'],'complement'))
    reject(lambda:representative([a],[float('inf'),1,1]))
    for key,bad in [('mutation',1.1),('crossover',-1),('generations',1.5)]:
        reject(lambda:search(m,4,2,True,cfg|{key:bad},path/'bad'))
    for key,bad in [('position',4),('members',[1,3]),('source','other'),('lookup_sha256','other')]:
        reject(lambda:paired(d,[s[0]|{key:bad},s[1]],1,42))
    example=[dict(measurement_id='0702/expert/44',role='expert',compound_id='demo')]
    screen(example,'0702')
    assert example[0]['representative']==example[0]['source_count']==''
    assert example[0]['operator']=='>' and example[0]['severity']==''
    panel=list(read(base/view/'validation_data.tsv'))
    assert assessment(panel,'structure_eligible')['status']=='ready'
    assert assessment(panel,'descriptor_eligible')['status']=='ready'
    assert assessment(panel,'binary_label_eligible')['status']=='unavailable'
    assert assessment(panel,'quantitative_value_eligible')['status']=='unavailable'
    assert evaluate(None,[], 'missing',path/'never',True)['status']=='unavailable'
    assert not (path/'never').exists()
    assert prepare([dict(reversed(list(rows[1].items())))],cfg)[0]['tpsa']==table[1]['tpsa']
    assert prepare([rows[1]|{'original':''}],cfg)[0]['value']==''
    assert prepare([rows[1]|{'raw_cas':'1979/6/1'}],cfg)[0]['flags']=='cas'
    assert prepare([rows[0]|{'smiles':'C.C'}],cfg)[0]['fragments']==2
    assert len(partition(table,[train[0]['id']],'complement')[0])==3
    reject(lambda:representative([a],None))
    from src.analysis import raw_toxcast, comparison, generations, representative_line
    source=path/'m5.tsv'
    source.write_text('aenm\tcasn\thitc\taeid\nTOX21_ERa_Agonist\t74-82-8\t1\t1\nTOX21_ERb_Agonist\t74-82-8\t0\t2\n')
    assert len(raw_toxcast(source,'0907')['74-82-8'])==1
    assert len(comparison(path/'demo',2,2,42))==2
    generations(path/'demo',path/'a/history.jsonl','demo','mock',lambda ids:dict(score=1),path/'points.jsonl')
    assert len((path/'points.jsonl').read_text().splitlines())==12
    class MockAxis:
        def axvline(self,value,**kw):
            self.label=json.loads(kw['label'])
    axis=MockAxis()
    assert representative_line(path/'figure_input.tsv',axis,1)==axis.label
    notebooks=list((ROOT/'notebook').rglob('*.ipynb'))
    assert len(notebooks)==11
    for notebook in notebooks:
        space={}
        for cell in json.loads(notebook.read_text())['cells']:
            if cell['cell_type']=='code':
                assert cell['execution_count'] is None and not cell['outputs']
                exec(compile(''.join(cell['source']),str(notebook),'exec'),space)
    print('PASS',[(x,version(x)) for x in ['rdkit','deap','xgboost','numpy']])

if __name__=='__main__':
    with TemporaryDirectory() as tmp: verify(Path(tmp))
