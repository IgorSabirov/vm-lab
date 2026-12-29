"""Exact comparison. Same named QI and same Gaussian-integer arithmetic as Qubit_Qutrit_906.
In the fixed-space control, A shifts and B stays on the original list of cells.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
import csv,sys,json
from pathlib import Path
from functools import lru_cache
import ring as r
from link_check import run as link
if not __debug__: raise RuntimeError('Assertions must be enabled')
root=Path(__file__).resolve().parent
cap=r.counts
def spatial(z,geo,rev):
    if geo: return r.qi(z,rev)
    return tuple((u,(m&10)+(z[(i+(-1 if rev else 1))%len(z)][1]&5))
                 for i,(u,m) in enumerate(z))
@lru_cache(None)
def site(m,law,rev):
    a,b=r.colors(m)
    if law!='joint' or not a*b: return r.sites(m,-1 if law=='minus' else 1,1,rev)
    # V = a SxS + b CxC. Denominator 4 per meeting.
    f=(0,2,1,3)
    g=(0,3,1,2) if rev else (0,2,3,1)
    j=-1 if rev else 1
    return ((r.mask(f[a],f[b]),(2,2*j)),(r.mask(g[a],g[b]),(2,-2*j)))
def before(z,law,rev):
    # For the adjoint the unswapped x coordinates equal the p coordinates on input.
    xmask=3 if rev else 12
    if law!='near': return 1
    occupied=[bool(m&xmask) for _,m in z]
    exponent=0
    for i,(_,m) in enumerate(z):
        if (m&5) and (m&10) and (occupied[i-1] or occupied[(i+1)%len(z)]):
            exponent+=(m&xmask).bit_count()
    return (-1)**exponent
def step(psi,law,geo,rev,dephase,k):
    res=defaultdict(lambda:r.ZERO)
    for old,c in psi.items():
        z=old if rev else spatial(old,geo,False)
        m=sum(bool(q&5) and bool(q&10) for _,q in z)
        choices=[((),(before(z,law,rev)*4**(k-m),0))]
        for u,q in z:
            choices=[(t+((u,w),),r.mul(f,g))for t,f in choices for w,g in site(q,law,rev)]
        for t,x in choices:
            new=spatial(t,geo,True) if rev else t
            res[new]=r.add(res[new],r.mul(c,(r.abs2(x),0) if dephase else x))
    return {z:a for z,a in res.items() if a!=r.ZERO}
def word(z):return ''.join('%X'%m for _,m in z)
def record(z0,psi,t,law,geo,meas,k,wr,raw):
    start=word(z0)
    den=4**(k*abs(t))
    d=den**2
    C=Counter(); A=Counter(); B=Counter(); words=Counter()
    for z,a in sorted(psi.items()):
        assert cap(z)==cap(z0)
        v=a[0] if meas else r.abs2(a)
        C[len(z)]+=v
        if start=='6':
            ca,cb=[next(x for _,m in z if (x:=r.colors(m)[i])) for i in (0,1)]
            A[ca]+=v;B[cb]+=v
        if start!='906':words[word(z)]+=v
        if raw is not None:
            raw.write(json.dumps([start,t,law,geo,int(meas),z,*a,d if meas else den],separators=(',',':'))+'\n')
    assert sum(C.values())==d
    def prob(x):return {i:str(F(y,d)) for i,y in sorted(x.items())}
    for n,p in sorted(C.items()):
        wr.writerow([start,t,law,geo,int(meas),n,F(p,d),len(psi)])
    return tuple(map(prob,(C,A,B,words)))
def simulate(start,steps,law,geo,rev,meas,wr,raw):
    s=-1 if rev else 1
    z0=r.initial(start); k=min(cap(z0))
    psi={z0:r.ONE}
    rows={}
    for j in range(1,steps+1):
        if start=='46' and not rev: assert all(r.geom(z)==z for z in psi)
        psi=step(psi,law,geo,rev,meas,k)
        rows[s*j]=record(z0,psi,s*j,law,geo,meas,k,wr,raw)
    if not meas:
        for _ in range(steps):psi=step(psi,law,geo,not rev,False,k)
        assert psi=={z0:(16**(k*steps),0)}
    return rows
def run(out):
    if out.exists() and any(out.iterdir()):raise ValueError('Output directory must be empty')
    out.mkdir(exist_ok=True,parents=True)
    link(out)
    old=list(csv.DictReader(open(root/'original.csv')))
    result={}
    with (out/'lengths.csv').open('w') as f,(out/'states.jsonl').open('w') as raw:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['start','t','law','I','dephased','N','probability','support'])
        for st,h in [('6',4),('906',9),('46',3)]:
            for mode in (['plus','minus','joint','near'] if st=='46' else ['plus','minus','joint']):
                for g in (0,1):
                    for deph in ([False] if mode in ('minus','near') else [False,True]):
                        for rev in (False,True):
                            snap=simulate(st,h,mode,g,rev,deph,wr,raw)
                            for t,row in snap.items():
                                result[st,t,mode,g,int(deph)]=row
                                if st!='46' and g and mode in ('plus','minus'):
                                    col='dephased' if deph else mode
                                    expected={int(x['N']):x[col] for x in old if x['start']==st and int(x['t'])==t and x[col]!='0'}
                                    assert row[0]==expected
    with (out/'small.json').open('w') as f:json.dump([list(k)+list(v) for k,v in result.items() if k[0]!='906'],f,indent=1)
    for t in range(-4,5):
        if not t:continue
        for m in (0,1):
            assert result['6',t,'plus',0,m][1:3]==result['6',t,'joint',0,m][1:3]
            assert result['6',t,'joint',1,m][0]=={1:'1'}
    assert result['6',3,'plus',1,0][0][2]=='1/8'
    assert result['6',-2,'plus',1,0][0][2]=='1/8'
    for g in (0,1):
        assert result['6',3,'plus',g,0][1]=={1:'1/8',2:'1/4',3:'5/8'}
        assert result['6',3,'minus',g,0][1]=={1:'5/8',2:'1/4',3:'1/8'}
    for law in ('plus','minus','joint','near'):
        print('46 +3',law,result['46',3,law,1,0][3])
    for mode,d in [('plus',0),('minus',0),('joint',0),('joint',1)]:
        print('6 +3',mode,'dephased',d,result['6',3,mode,1,d])
    for rev in (1,-1):
        for k in range(1,10):
            t=k*rev
            u,v=[result['906',t,law,1,0][0] for law in ('plus','joint')]
            if u!=v:
                print('906 first difference',t,u,v)
                break
if __name__=='__main__':run(Path(sys.argv[1]))
