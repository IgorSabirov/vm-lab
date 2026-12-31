"""Sensitivity experiment only. No identification of G3 clock with energy release."""
from pathlib import Path
import numpy as np
import csv,gzip,sys,math
from detector import compose
import coupling as c
import engine as e
from functools import lru_cache

src,out=map(Path,sys.argv[1:3]);out.mkdir(exist_ok=True,parents=True)
sensor=sys.argv[3] if len(sys.argv)>3 else 'trigger_cuts'
assert sensor in ('trigger_cuts','split_cuts')
windows=[('early',8),('cycle',72)]
with open(src/'projection.csv') as f:cases=list(csv.DictReader(f))
n=len(cases);assert n==9972
counts=np.zeros((2,n,24),dtype=np.int32)
gates=np.array([bool(z['first_W']) for z in cases])
assert gates.sum()==4948
last=np.array([int(z['l']) for z in cases])
with gzip.open(src/'raw.csv.gz','rt') as f:
    tab=csv.reader(f)
    h=next(tab);p=h.index(sensor)
    for a,b in zip(tab,tab,strict=True):
        i=int(a[0])-1;k=int(a[1])
        assert a[:2]==b[:2] and a[2]=='00' and b[2]=='11'
        diff=int(a[p],16)^int(b[p],16)
        while diff:
            j=(diff&-diff).bit_length()-1
            if 1<=k<=8:counts[0,i,j]+=1
            if last[i]<=k<last[i]+72:counts[1,i,j]+=1
            diff&=diff-1
for col,name in enumerate(['early_cuts','cuts72']):
    if sensor=='trigger_cuts':assert np.array_equal((counts[col]>0).sum(axis=1),[int(z[name]) for z in cases])
np.savez_compressed(out/'counts.npz',early=counts[0],cycle=counts[1],W=gates)
w='B';s=-1
marks=[[c.markers[c.motif(w,i),h] for h in range(8)] for i in range(24)]
energy=[c.E[w,s,i] for i in range(24)]
T=sorted({t for z in marks for t in z if t is not None})
A=np.array([[z.count(t)*(energy[(i+s)%24]-energy[i]) for i,z in enumerate(marks)] for t in T],dtype='i')
u=np.array([sum(z.count(t)*energy[i] for i,z in enumerate(marks)) for t in T],dtype='i')
assert u.sum()==341
@lru_cache(None)
def run(t,b,q):
    return e.solve('B',w=.02230,F=1.,lam=1.,q=q,table='L',law=(np.array(t),np.array(b)),birth=c.begin)
origin=compose(w,s,energy,[0.]*24,marks)
assert np.allclose(origin.u,u,atol=1.e-13,rtol=0.)
proj=[];rows=[];summary=[]
for j,(win,H) in enumerate(windows):
 for g in (False,True):
    z=counts[j,gates==g]
    vec=z.mean(axis=0)/H
    seen=np.zeros((3,len(z)),dtype='i')
    for shift in range(24):
        d=np.roll(z,shift,axis=1)@A.T
        dose=d.sum(axis=1)
        shape=d*int(u.sum())-dose[:,None]*u[None,:]
        seen+=np.array([(d!=0).any(axis=1),dose!=0,(shape!=0).any(axis=1)])
        h=compose(w,s,energy,np.roll(vec,shift),marks)
        assert np.allclose(d.mean(axis=0)/H,np.array(h.u)-u,atol=1.e-12,rtol=0.)
        for mode in ('raw','anchor328'):
            scale,b=h.normalize(mode,origin.total)
            paired=[]
            for q in (3200,1600):
                a=run(h.t,b,q);o=run(origin.t,origin.b_raw,q)
                assert max(a[4],o[4])<1e-8
                paired.append([1e6*math.log(a[k]/o[k]) for k in range(4)])
            rows.append([win,int(g),len(z),shift,'fixed_341' if mode!='raw' else 'raw',h.total,scale,*paired[0],paired[1][0]])
    for name,v in zip(('profile','dose','shape'),seen):
        proj.append([win,int(g),len(z),name,int((v==0).sum()),int(((v>0)&(v<24)).sum()),int((v==24).sum())])
    for mode in ('raw','fixed_341'):
        sub=[r for r in rows if r[0]==win and r[1]==g and r[4]==mode]
        assert len(sub)==24
        D=[r[7] for r in sub]
        summary.append([win,int(g),len(z),mode,min(D),max(D),max(abs(r[7]-r[-1]) for r in sub)])
def save(name,head,lines):
 with open(out/name,'w') as stream:
    f=csv.writer(stream,lineterminator='\n');f.writerow(head.split());f.writerows(lines)
save('pass.csv','window W_changed n signal never some all',proj)
save('conditional.csv','window W_changed n alignment scale_mode U mult D5 Yp Li10 Neff D5_q1600',rows)
save('envelope.csv','window W_changed n scale_mode min_D5 max_D5 max_grid_delta',summary)
print('distinct integrations',run.cache_info(),flush=True)
