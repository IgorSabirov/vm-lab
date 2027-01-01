"""An exact seventh-order readout, and independent finite-time tests. Coefficients derived from the Hamiltonian, not fitted to time trajectories."""
import math,csv,sys,collections
import numpy as np, sympy as sy
from fractions import Fraction as F
from pathlib import Path
out=Path(sys.argv[1]);read=lambda f:list(csv.DictReader(open(out/f)))
def write(f,h,rows):
    with open(out/f,'w')as fp:
        w=csv.writer(fp);w.writerow(h.split());w.writerows(rows)
D={}
for r in read('full.csv'):D.setdefault(r['start'],{})[r['lower'],r['raise']]=sy.Rational(r['c7'])
keys=list(next(iter(D.values())))
V=sy.Matrix([[d[k]for k in keys]for d in D.values()])
g=V*V.T
v=V.T*g.inv(method='DM')*sy.ones(35,1)
assert V*v==sy.ones(35,1)
write('decoder.csv','lower raise weight float',[[*k,str(z),float(z)]for k,z in zip(keys,v)])
vi=np.array(v,float).ravel()
print('Euclidean norm',np.linalg.norm(vi))
G={r['input']:[tuple(w.split('-')) for w in r['components'].split()] for r in read('independent_phases.csv')if int(r['invariant_pairs'])>0}
coef={r['input']:float(F(r['imag49']))for r in read('independent_phases.csv')}
print('templates',len(G))
stats=[];gauge=[];comparison=[];prev={};prior={}
for depth in [4,5,6]:
    numerical=collections.defaultdict(dict)
    for r in read('spectrum%d.csv'%depth):
        numerical[r['input'],float(r['t'])][r['lower'],r['raise']]=complex(float(r['real_div_abs_t7']),float(r['odd_div_abs_t7']))
    by_time=collections.defaultdict(list);ug={}
    for (word,t),r in numerical.items():
        assert set(r)==set(keys)
        u=np.array([r[k]for k in keys])
        if (word,t)in prev:comparison.append([depth,word,t,max(abs(u-prev[word,t])),max(abs(u-prev[word,t]))*abs(t)**7])
        ug[word,t]=u
        score=np.dot(vi,u.imag)
        by_time[t].append(np.sign(t)*score)
        if word not in G:continue
        get=lambda a,b:r[a,b] if (a,b)in r else r[b,a].conjugate()
        z=math.prod(get(a,b)for a,b in G[word])
        gauge.append([depth,word,t,z.real,z.imag,coef[word],z.imag*np.sign(t)/coef[word]])
    prev=ug
    for t,v0 in by_time.items():stats.append([depth,t,len(v0),sum(v>0 for v in v0),min(v0),max(v0)])
    print(depth,[row[1:4]for row in stats if row[0]==depth and row[1]>0])
write('decoder_check.csv','depth t n positive min_signed max_signed',stats)
write('phase_product.csv','depth input t re_scaled im_scaled expected signed_ratio',gauge)
write('convergence.csv','depth input t max_scaled_change max_change',comparison)
