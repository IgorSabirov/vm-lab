"""Reconstruct the work balance independently from dense scalar records."""
import os,csv
from pathlib import Path
import numpy as np
from collections import defaultdict
from validate_raw import static
D=Path(os.environ.get("S2OUT",Path(__file__).resolve().parent))
def read(key):
    with open(D/'results'/(key+'.csv')) as f:return list(csv.DictReader(f))
def index(w):return w['root'],w['j'],w['setting']
def same(a,b,tol=1.e-8):assert np.max(np.abs(np.asarray(a,float)-np.asarray(b,float)))<tol
q=defaultdict(list)
for r in read('energy_path'):q[index(r)].append(r)
summary=read('energy')
assert len(q)==len(summary)==48
d={(index(a),int(a['t'])):a for a in read('dry')}
for a in summary:
    tag,j,s=index(a)
    w=q[index(a)]
    assert [int(r['block']) for r in w]==list(range(251)) and j in '03' and s[0]=='C'
    m=int(a['m']);fn=Path(s+'4')/f'{tag}_4_{j}.npz'
    with np.load(D/'state'/fn) as f:X=f['x'][:,:m];v=f['v'][:m];th=f['th']
    with np.load(D/'dry'/fn) as f:u=f['v0']
    k,U,Q,W,T,R,B=[np.array([float(r[field]) for r in w]) for field in ('K','U','Q','W','T','total_residual','core_keep')]
    same(k[0]+U[0],static(X[0],u));same(k[-1]+U[-1],static(X[-1],v))
    same(U[::25],[static(z,np.zeros_like(z)) for z in X])
    same(B[::25],[d[index(a),t]['wet_core'] for t in range(0,61,6)])
    same(W,(k+U)-(k[0]+U[0])-Q.cumsum())
    # The total centre of mass velocity is zero to rounding accuracy.
    same(Q[1:],k[1:]*(1-th[:,1]**(-2)),1.e-7)
    same(T[-1],np.sum((v-v.mean(0))**2)/(3*m-3));same(max(T[1:]),a['peakT'])
    same(W[-1]/m,a['work_per']);same(Q.sum()/m,a['heat_per'])
    same((k[-1]+U[-1]-k[0]-U[0])/m,a['dE_per'])
    same(R[1:],np.cumsum(th[:,5]-th[:,4]))
    assert len(a['path_hash'])==64
    ii=np.flatnonzero(B<.9)
    if len(ii):same(ii[0]*.24,a['time90'])
    else:assert a['time90']==''
print('OK 48 paths x 251 samples, total residual max',max(float(a['residual_max']) for a in summary))
