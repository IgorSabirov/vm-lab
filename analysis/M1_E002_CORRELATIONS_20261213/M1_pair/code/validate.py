"""Second readout, coded independently of analysis.py. Time in seconds."""
import sys,csv,json,zipfile
from pathlib import Path
from collections import Counter
import numpy as np
from independent import rhs
dest=Path(sys.argv[1])
assert zipfile.ZipFile('inputs/m1_seven_tick_test.zip').read('active.cpp')==Path('inputs/active.cpp').read_bytes()
def journal(t,n):
    clock=np.r_[0,t[0,:n]]
    a=[]
    for r in t:
        q=r[r<=clock[-1]+1e-10]
        i=clock.searchsorted(q)-1
        ph=i+(q-clock[i])/(clock[i+1]-clock[i])
        a.append(np.floor(100*ph+.5).astype(int).tolist())
    return json.dumps(a,separators=(',',':'))
def dicts(t,n):
    return [{journal(a,n) for a in t[:,b]} for b in (0,1)]
test=json.loads(Path('dictionary.json').read_text())
for step in ['250','125','62.5','31.25','15.625']:
    f=np.load(dest/('run_'+step+'.npz'));t=f['times']
    first=next(n+3 for n in range(1,65) if not set.intersection(*dicts(t,n)))
    assert first==12
    assert all(journal(a,3)==json.dumps([[100,200,300]]+[[112,222]]*3+[[101,201]]*3,separators=(',',':')) for a in f['pre'])
    S=t[:,1,0,:64];O=t[:,0,0,:64]
    diff=np.concatenate([S,O]).mean(0)-O.mean(0)
    assert np.flatnonzero(abs(diff)>1e-6)[0]+4==8
    if step=='15.625':
        tab={w:b for b,words in enumerate(dicts(t,9)) for w in words};assert tab==test
        full=np.load(dest/'adaptive_direct.npz')['times']
        assert all(journal(k,9)==journal(l,9) for k,l in zip(t.reshape(64,7,-1),full.reshape(64,7,-1)))
        y=f['y'];v=y.copy();v[:,0]*=-1
        def watts(z):return (.025*.019-.027*.0086)*np.dot(np.cos(z[1:8]),z[9:])*rhs(0,z)[8]
        p=5e5*np.mean([watts(a)-watts(b) for a,b in zip(v,y)])
        assert abs(p-.752965694815318)<1e-8
        print('mass-matrix power, microwatt',p)
        print('distinct records O,S',list(map(len,dicts(t,9))))
        print('time t4,t8,t67 D-O, s',diff[[0,4,-1]])
for step in ('15.625','31.25'):
    h=np.load(dest/('holdout_'+step+'.npz'));t=h['times']
    assert not set.intersection(*dicts(t,9))
    assert all(journal(a,3)==json.dumps([[100,200,300]]+[[112,222]]*3+[[101,201]]*3,separators=(',',':')) for a in h['pre'])
    table=[(i,b,test.get(journal(a,9),-1)) for i,pair in enumerate(t) for b,a in enumerate(pair)]
    assert [(i,b,pred) for i,b,pred in table if pred!=b]==[(4,1,-1)]
    assert max(abs(h['raw']-h['y']).ravel())<2e-11
    print('holdout',step,'missing speed',h['init'][4,10])
print('Validation passed')
