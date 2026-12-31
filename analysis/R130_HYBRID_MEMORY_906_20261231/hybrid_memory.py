"""Non-invasive R130 observer and optional W/R adapter on a classical empty lower row."""
from pathlib import Path
import cmath, csv, sys
from functools import lru_cache
ROOT=Path(__file__).resolve().parent
JW=ROOT/'JointWrites_906'
PARENT=ROOT.parent/'R130_NATIVE_VACUUM_BEATS_906_20261230'/'Native_906'/'source'
sys.path[:0]=[str(PARENT),str(JW/'synch')]
import Hybrid_906 as original
import tagged as G

def rows(path):
    with open(path,newline='') as f: yield from csv.DictReader(f)

def oscillator(alpha,sign,drive):
    """Same coherent label as Parts_906/src/hybrid.py:osc, one step."""
    r=cmath.exp(-1j*sign)
    return r*alpha+(r-1)*drive/2

def active(z):
    return sum(1<<(int(a[1:])-1) for (a,c),(_,d) in z if c and d and c!=d)

def swap(z):
    a=next(j for j,(u,v) in enumerate(z) if u[0]=='A1')
    (p,c),(q,d)=z[a]
    assert c and d and c!=d
    return z[:a]+(((p,d),(q,c)),)+z[a+1:]

@lru_cache(maxsize=131072)
def bare(z,s):
    y=G.L(z,-1) if s<0 else z
    out,commands,E,_=G.step_after_L(y,s)
    if s>0:out=G.L(out,1)
    return out,tuple(commands),E

def tick(z,s,patch=None):
    """The cut is the input of a whole G or inverse G step."""
    if patch is None:
        out,ops,E=bare(z,s)
    elif s<0:
        out,ops,E,_=G.step_after_L(G.L(z,-1,patch),s)
    else:
        pre,ops,E,_=G.step_after_L(z,s)
        out=G.L(pre,1,patch)
    drive=s*(len(out)-len(z))
    on=active(z if s<0 else out)
    assert drive==s*sum(1 if op[0][0]=='S' else -1 for op in ops)
    return out,tuple(ops),E,drive,on

@lru_cache(maxsize=256)
def natural(w,s):
    x=G.start(w)
    traj=[x]
    for k in range(72):
        x=bare(x,s)[0];traj.append(x)
    return traj

def prepared(r):
    """Common full-step boundary after completing inverse I at the second write."""
    k,l=int(r['k']),int(r['l'])
    p,q=map(G.patch,r['tweaks'].split())
    ref=natural(r['start'],-1)
    x=ref[k]
    for h in range(k,l+1):
        tweak=p if h==k else q if h==l else None
        if h==l:
            assert G.show(G.L(x,-1,q))==r['alt']
            assert G.show(G.L(ref[h],-1))==r['postL']
        x=G.step_after_L(G.L(x,-1,tweak),-1)[0]
    return ref[l+1],x

def observe(z,s,alpha=0j,patch=None):
    """Sensor API. No choice of a reader, coupling factor, or detection time."""
    out,ops,E,d,on=tick(z,s,patch)
    return out,dict(N_before=len(z),N_after=len(out),S=sum(u[0][0]=='S' for u in ops),
                    J=sum(u[0][0]=='J' for u in ops),I=ops,E=E,d=d,alpha_before=alpha,
                    alpha=oscillator(alpha,s,d),eligible_A=on,W_A1=on&1)

def coupled(z,s,path,rate,read,substrate):
    """Parts gate before inverse colour, after forward colour. W always on.
    read=False still evolves the LJ substrate and disables the return exchange."""
    if s>0:z,ops,E=bare(z,s)
    on=active(z)&1
    path=path+(on,)
    event=substrate(s,rate,path)
    do=bool(read and on and event[2])
    if do:z=swap(z)
    if s<0:z,ops,E=bare(z,s)
    return z,path,(ops,E,on,do)
