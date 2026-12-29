"""Exact two-lane qutrit channel, single 16-node named ring.
No operations inside U^3 or U^4, no branch dropped. Physical port colours start at 1.
"""
from pathlib import Path
import sys,json,itertools
from collections import defaultdict,Counter
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import internal as d
r=d.r
if not __debug__: raise RuntimeError()
N=16
C=(0,8)
def enc(j,c):
    # (S x S) J^dag |2+j,1> or an unencoded control. Denominator 2.
    if c=='plain':return [(j+2,1,(2,0))]
    return [(j+2,1,(1,-1)),((2,1)[j],3,(1,1))]
def prepare(j,c):
    q={}
    for e,f in itertools.product(enc(j//2,c),enc(j%2,c)):
        w=[0]*N
        for p,(a,b,amp) in zip(C,(e,f)):
            w[p]=r.mask(0,3);w[p+1]=r.mask(2,b);w[p+3]=r.mask(a,0)
        x=r.initial(''.join('%X'%m for m in w))
        q[x]=r.mul(e[2],f[2])
    assert sum(map(r.abs2,q.values()))==16
    return q
def evolve(q,rev=False,law='joint',geo=True):
    return d.step(q,law,geo,rev,False,4)
def checknorm(q,w):
    assert sum(map(r.abs2,q.values()))==w*w
    assert all(r.counts(z)==(4,4) for z in q)
def den(t):return 4*256**t
def anchor(t):
    z=r.initial('0'*N)
    for _ in range(t): z=r.move(z,False)
    return tuple(k for k,_ in z)
def physical(z):
    # After two or three free transfers the canonical anchor is translated by one.
    return z[1:]+z[:1]

def snapshot(q,j,t):
    assert len(q)==16
    result={}
    for z,c in q.items():
        assert tuple(k for k,_ in z)==anchor(t)
        m=[v for _,v in physical(z)]
        bits=[];receiver=0;ph=0
        for p,b in zip(C,divmod(j,2)):
            a,h=r.colors(m[p])
            assert a in (1,3) and h in (1,3) and m[p+1]==8
            x=(a-1)//2;y=(h-1)//2
            bits.extend([x,y])
            u,v=r.colors(m[p-2]); assert v==0 and u in (1,3)
            k=(u-1)//2
            assert k==b^(1^y^x)
            receiver=2*receiver+k
            ph+=y+2*k*y
        target=r.mul((den(3)//4,0),[(1,0),(0,1),(-1,0),(0,-1)][ph%4])
        assert c==target,(j,bits,c,target)
        key=''.join(map(str,bits))
        assert key not in result
        result[key]=[receiver,ph%4]
    return result
def trace_lengths(q,t):
    p=Counter()
    for z,v in q.items():p[len(z)]+=r.abs2(v)
    return {n:str(F(k,den(t)**2)) for n,k in sorted(p.items())}
def run():
    marks={};table={};controls={};hist={}
    for j in range(4):
        q=q0=prepare(j,'code')
        for t in range(1,5):
            q=evolve(q);checknorm(q,den(t))
            if t<=3:assert {len(z) for z in q}=={N}
            if t==2:
                assert len(q)==4
                for z in q:
                    assert tuple(k for k,_ in z)==anchor(t)
                    z=physical(z)
                    for p,b in zip(C,divmod(j,2)):
                        assert r.colors(z[p+1][1])==(2+b,1)
                        assert (r.colors(z[p-1][1])[0],r.colors(z[p][1])[1]) in ((2,3),(3,2))
            if t==3:
                table[j]=snapshot(q,j,t)
                split=[z for z,_ in q.items() if all(physical(z)[p][1]==3 for p in C)]
                assert len(split)==1
                branch=evolve({split[0]:q[split[0]]})
            if t==4:
                assert trace_lengths(q,t)=={16:'9/16',17:'3/8',18:'1/16'}
                hist[j]=trace_lengths(q,t)
                qq={z:v for z,v in q.items() if len(z)==18}
                assert qq==branch and len(qq)==1
                z,a=next(iter(qq.items()))
                assert a==(den(4)//4,0)
                # Bob's output is the only colour variation, even in named space.
                marks[j]=z
        for t in range(4): q=evolve(q,True)
        assert q=={z:(a*256**8,b*256**8) for z,(a,b) in q0.items()}
        for c,law,g in [('plain','joint',True),('code','plus',True),('code','minus',True),('code','joint',False)]:
            q=prepare(j,c)
            for t in range(1,5):q=evolve(q,False,law,g)
            checknorm(q,den(4))
            controls.setdefault(c+'_'+law+'_'+str(g),{})[j]=trace_lengths(q,4)
    assert all(tuple(n for n,_ in z)==tuple(n for n,_ in marks[0]) for z in marks.values())
    positions=[i for i in range(N+2) if len({z[i] for z in marks.values()})>1]
    assert len(positions)==2
    for bit in (0,1):
        k=next(i for i in positions if marks[0][i]!=marks[1<<bit][i])
        for j in range(4):assert r.colors(marks[j][k][1])==(3-((j>>bit)&1),0)
    # Averaging the raw receiver over 16 messages gives I4/4 for any state.
    for j,k in itertools.product(range(4),repeat=2):
        raw=defaultdict(lambda:r.ZERO);corrected=defaultdict(lambda:r.ZERO)
        for s in table[j]:
            x,y,z,w=map(int,s)
            i,p=table[j][s];h,q=table[k][s]
            exp=[(1,0),(0,1),(-1,0),(0,-1)]
            raw[i,h]=r.add(raw[i,h],exp[(p-q)%4])
            def undo(i,p):
                a,b=divmod(i,2)
                return 2*(a^1^x^y)+(b^1^z^w),(p-2*(a*y+b*w))%4
            a,b=undo(i,p);c,e=undo(h,q)
            corrected[a,c]=r.add(corrected[a,c],exp[(b-e)%4])
        assert {loc:q for loc,q in raw.items() if q!=r.ZERO}==({(z,z):(4,0) for z in range(4)} if j==k else {})
        assert dict(corrected)=={(j,k):(16,0)}
    return {'at3_receiver_index_and_exponent_i':table,'at4_lengths':hist,
        'at4_success_named_basis':marks,'at4_success_words':[d.word(z) for z in marks.values()],
        'at4_control_lengths':controls}
if __name__=='__main__':print(json.dumps(run(),indent=1))

