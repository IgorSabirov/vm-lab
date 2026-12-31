"""Verification of matched thermostat histories, including reference runs."""
import os,csv
from pathlib import Path
import numpy as np
from validate_raw import inventory,static,ids,sha
D=Path(os.environ.get("S2OUT",Path(__file__).resolve().parent))
geom,_=inventory()
def records(name):
    with open(D/'results'/(name+'.csv')) as f:
        return {(r['root'],r['setting'],r['j'],int(r['t'])):r for r in csv.DictReader(f)}
data=records('history')
dry=records('dry')
assert data.keys()==dry.keys() and len(data)==1056
summary=[];checks=0
for tag,s,j,t in data:
    if t!=60:continue
    name=Path(s+'4')/f'{tag}_4_{j}.npz'
    with np.load(D/'history'/name) as z:X=z['x'];V=z['v'];th=z['th']
    with np.load(D/'state'/name) as z:
        assert np.array_equal(th[:,1],z['th'][:,1])
        if s=='CS' and j in '03':
            assert sha(z['x'],z['v'],z['th'])==data[tag,s,j,60]['wet_replay_hash']
            checks+=1
    with np.load(D/'dry'/name) as z:
        assert np.array_equal(X[0],z['x'][0]) and abs(static(X[0],z['v0'])-th[0,4])<1e-8
    assert X.shape==(11,len(V),3) and np.isfinite(th).all()
    assert abs(static(X[-1],V)-th[-1,6])<1e-8
    assert np.array_equal(th[:-1,6],th[1:,4])
    delta=(th[:,1]**2-1)*(3*len(V)-3)*th[:,2]/2
    assert np.max(abs(th[:,6]-th[:,5]-delta))<1e-8
    R={'CS':2.65,'CM':3.025,'CL':3.4}[s]
    core=np.isin(ids(geom[tag,R]['G1_ids']),ids(geom[tag,2.65]['G1_ids']))
    a,b=np.triu_indices(len(V),1)
    pairs=(np.sum((X[:,a]-X[:,b])**2,axis=2)<=1.35**2)
    for i,x in enumerate(pairs):
        row=data[tag,s,j,i*6]
        assert abs(float(row['core'])-np.mean(x[pairs[0]&core[a]&core[b]]))<1e-9
        assert abs(float(row['kept'])-np.mean(x[pairs[0]]))<1e-9
        assert int(row['ret'])==len(ids(row['ids']))
        assert set(ids(row['ids']))<=set(ids(data[tag,s,j,0]['ids']))
    summary.append((s,j,data[tag,s,j,60],dry[tag,s,j,60]))
assert checks==16 and len(summary)==96 and len(list((D/'history').glob('*/*.npz')))==96
print('OK 96 isolated runs, 24 000 factors, 16 full-system replays')
for s in ('CS','CM','CL'):
    q=[(a,b) for k,j,a,b in summary if k==s and j in '03']
    print(s,len(q),'initial / history / wet',sum(int(a['D5init']) for a,b in q),sum(int(a['ret']) for a,b in q),sum(int(b['wet_ret']) for a,b in q),'core',np.mean([float(a['core']) for a,b in q]))
