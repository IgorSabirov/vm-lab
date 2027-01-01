"""Cross transport and the base layer swap with the nine internal factors.
Finite structural interventions only. No detector, different reference state.
"""
import csv
import math
from itertools import product
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from .kernel import Engine, WORDS, BITS, paths, prepare, crossings, inv, canonical
from .lower import out

FACTORS=BITS+"TS"
METRICS="N E_cum splits_cum merges_cum trigger_cum rad writes".split()
HORIZON=6

def task(key):
    name,s,lo,t,a=key
    top=WORDS.get(name,name)
    H=Engine(top,motion=t,swap=a)
    block=np.empty((512,HORIZON,len(METRICS)))
    for i in range(256):
        mask=(i&127)|((i&128)<<1)
        start=H.init(0,prepare(lo,mask))
        for j,f,k,norm,hit,sp,mg,J,c13,c31,L,rad,writes,*_ in paths(H,start,s,mask,HORIZON):
            E=(J if mask&256 else crossings(top,s,j+1)) if t else 0
            block[mask+f*128,j]=L,E,sp,mg,hit,rad,writes
    block[:,:,1:5]=block[:,:,1:5].cumsum(axis=1)
    assert np.max(abs(block[:,:,0]-len(top)-block[:,:,2]+block[:,:,3]))<1e-10
    return block

def witness():
    result={}
    for t,a in product((False,True),repeat=2):
        H=Engine("000",motion=t,swap=a)
        z=H.init(lower="328")
        y,_=H.classical(z,1)
        assert canonical(*H.classical(y,-1)[0])==z
        result["T"+str(int(t))]={"lower":out(y[2]),"Xi":inv(y[2])[1]}
        assert inv(z[2])[1]==0 and inv(y[2])[1]==(0 if t else -1)
        for s in (-1,1):
            for m in range(16):
                H=Engine(f"{m:X}12",motion=t,swap=a)
                z=H.init(lower="328")
                y,_=H.classical(z,s)
                assert canonical(*H.classical(y,-s)[0])==z
        for law in ("S","G","solo","minus"):
            for m in range(64):
                if (m&16 and not m&5) or (m&32 and not m&10):continue
                for y,c in H.mix(bytes([m]),law,1):
                    assert dict(H.mix(y,law,-1))[bytes([m])]==c.conjugate()
    return result

def run(outdir,jobs):
    from . import crystal
    from .effects import transform
    d=Path(outdir)
    cases=[(w,s,lo) for w,s,lo in product(("A","B","221"),(1,-1),("328","B20"))]
    jobspec=[(*case,t,a) for case in cases for a,t in product((False,True),repeat=2)]
    n=len(FACTORS)
    masks=np.arange(1<<n)
    pop=np.array([i.bit_count() for i in range(len(masks))])
    err=0.
    with ProcessPoolExecutor(jobs) as pool, (d/"structural.csv").open("w") as f, (d/"structural_phi.csv").open("w") as g:
        raw=csv.writer(f,lineterminator="\n")
        phi=csv.writer(g,lineterminator="\n")
        raw.writerow(["word","sign","lower","step","mask","order",*METRICS,*["h_"+m for m in METRICS]])
        phi.writerow(["word","sign","lower","step","factor",*METRICS])
        results=pool.map(task,jobspec)
        for case in cases:
            x=np.concatenate([next(results) for _ in range(4)])
            h=transform(x,-1)
            err=max(err,float(np.max(abs(transform(h,1)-x))))
            for mask,v in enumerate(x):
                for j,q in enumerate(v):
                    raw.writerow([*case,j+1,mask,int(pop[mask]),*q,*h[mask,j]])
            check=0.
            for i,c in enumerate(FACTORS):
                off=masks[masks&(1<<i)==0]
                on=off+(1<<i)
                p=(h[on]/pop[on,None,None]).sum(0)
                weights=np.array([1/(n*math.comb(n-1,int(k))) for k in pop[off]])
                err=max(err,float(np.max(abs(p-((x[on]-x[off])*weights[:,None,None]).sum(0)))))
                check+=p
                for j,v in enumerate(p):
                    phi.writerow([*case,j+1,c,*v])
            err=max(err,float(np.max(abs(check-x[-1]+x[0]))))
    assert err<1.e-10
    return dict(cases=len(cases),masks=len(masks),steps=HORIZON,max_error=err,xi=witness())
