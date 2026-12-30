"""Check joins across independently produced finite certificates."""
from pathlib import Path
import csv,sys,collections
sys.path.insert(0,'observable')
import verify as obs
if not __debug__:raise RuntimeError()
out=Path(sys.argv[1])
def read(p):return list(csv.DictReader(open(p)))
def get(p):return read(out/(p+'.csv'))
nine={r['code'] for r in get('direct')}
p={r['code']:r for r in get('candidates')}
assert len(nine)==9 and nine=={k for k,r in p.items()if r['E123']=='1'}
assert set(p)==set(obs.support())
assert all(all((v['solo'+j],v['contact'+j]) in {('123','321'),('132','312'),('213','231')} for j in 'AB')for k,v in p.items() if k in nine)
g=(out/'fit.txt').read_text().strip()
assert nine&{k for k,r in p.items()if r['any_layer']=='1'}=={g}
drop={}
for r in get('cycles8'):
    key=r['law'];assert key not in drop and int(r['N'])==int(r['return'])==8
    for s in [1,-1]:obs.check(key,8,s,r['x'],r['y'],8,'2222')
    drop[key]=r
assert set(drop)==nine-{g}
assert [r for r in read('observable/positive.csv')if r['N']=='8']==[dict(law=g,N='8',folded='38824',from_past='11',from_future='13')]
print('Exact intersection of one-pair and profile tests',g)
windows=read('observable/windows.csv')
for d in [3,4,8]:
    w=[r for r in windows if r['weights']=='2222'and int(r['n'])!=d]
    survive=set(p)-{r['law']for r in w if not int(r['mask'])}
    assert len(survive)>=2 and g in survive
    print('without',d,'at most 20',sorted(survive))
for word,counts in [('00005AF',(16,3,1)),('001482F',(64,1,1))]:
    t=next(r for r in get('one_step')if r['mask']==word)
    assert tuple(int(t[k]) for k in ('J0+','J0-','J0both'))==counts
    # Independent exact cross powers on these two observations.
    tests=[]
    for sign in '+-':
        n=int(t['N'+('plus'if sign=='+'else'minus')])
        a,b=map(int,t['R'+('plus'if sign=='+'else'minus')].split('/'))
        match=set()
        for k in p:
            f=dict(zip(map(obs.decode,range(16)),obs.parse(k)))
            if sign=='-':f={b1:a1 for a1,b1 in f.items()}
            u=obs.tick(obs.parse(word),f,1 if sign=='+'else -1)
            m,q,j=obs.profile(u)
            if (m**m*j[0])**n*b**m==q**n*a**m:match.add(k)
        tests.append(match)
    assert tuple(map(len,tests))==counts[:2] and tests[0]&tests[1]=={g}
    print(word,counts,'E intersections',list(map(lambda t:len(t&nine),tests)))
