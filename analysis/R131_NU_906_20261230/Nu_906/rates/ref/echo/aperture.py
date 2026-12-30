"""Readout controls. Deliberately separate from the registered R131 comparison."""
import os,sys
sys.path.insert(0,os.getcwd())
from collections import defaultdict
from fractions import Fraction as F
import numpy as np
from prep import write,OUT
import coupling as c
import engine as e
a={(r['word'],r['case'],int(r['cut'])):F(r['mean_shift']) for r in e.read(OUT/'bridge_cuts.csv')if r['sign']=='-1'}
def series(w,case,k,kind):
    z=defaultdict(F)
    for i in range(24):
        v=a[w,case,i]
        for dx,p in [(0,1-v),(k,v)]:
            u=(i+dx)%24
            j=i if kind=='support'else u
            f=u if kind=='support'else i
            for h in range(8):
                t=c.markers[c.motif(w,f),h]
                if t is not None:z[t]+=p*c.E[w,-1,j]
    return {t:b for t,b in z.items() if b}
def calculate(z,q):
    t=np.array(sorted(z));v=np.array([float(z[k]/4608) for k in t])
    return e.solve('A',w=.02230,F=1.,lam=1.,q=q,table='L',law=(t,v),birth=c.begin)[:3]
cuts=[];rows=[];bbn=[]
for w,m,n in [('A','real_minus','real_deph'),('B','i_minus','i_conj')]:
    for i in range(24):
        d=a[w,m,i]-a[w,n,i]
        if d:
            cuts.append([w,m,n,i,c.motif(w,i),d,*[c.E[w,-1,(i+k)%24]for k in [-2,-1,0,1,2]]])
            assert c.E[w,-1,i]==c.E[w,-1,(i-1)%24]
    for kind in ['cut','support']:
        for k in range(-11,13):
            z=series(w,m,k,kind);y=series(w,n,k,kind)
            dv=[z.get(t,0)-y.get(t,0)for t in z.keys()|y.keys()]
            rows.append([w,kind,k,sum(x!=0 for x in dv),sum(dv),sum(map(abs,dv))])
            if k==0 or (kind=='cut'and k==-1):assert z==y
            if (kind=='cut' and abs(k)<=2) or (kind=='support' and k==-1):
                for q in (800,1600,3200):
                    bbn.append([w,kind,k,q,*1e6*np.log(calculate(z,q)/calculate(y,q))])
write('aperture_blind','word left right cut motif mean_shift_delta Em2 Em1 E0 Ep1 Ep2',cuts)
write('aperture_all','word readout shift changed_times delta_units L1_units',rows)
write('aperture_bbn','word readout shift q D Y Li',bbn)
print(cuts)
