"""Conditional no-go for the complete q maps. Pure standard Python 3.11+."""
from itertools import product
from array import array
from collections import Counter
import json, sys
assert __debug__
cyc=(2,1,9,6)
cyc2=(10,5,13,14)
def P(x,h):
    for c in (cyc,cyc2):
        if x in c:return c[(c.index(x)+h)%4]
    return x
def q(x): return (x&3).bit_count()
def free(x):
    assert q(x)==1
    return (x>>(3 if x&1 else 2))&1
def test_local():
    for x,h in product(range(16),(-1,0,1)):
        y=P(x,h)
        assert q(y)==q(x) and P(y,-h)==x
        if not h or q(x)!=1:
            assert x==y
        else:
            l,f=x&1,free(x)
            assert (y&1,free(y))==((1-f,l) if h==1 else (f,1-l))
def D(w,h):
    N=len(w)
    b=[int(q(x)==2)for x in w]
    return tuple(P(x,h*(b[i-1]-b[(i+1)%N])) for i,x in enumerate(w))
def step(w,s):
    N=len(w)
    if s>0:
        z=D(w,1)
        return tuple((x&10)|(z[(i+1)%N]&5) for i,x in enumerate(z))
    return D(tuple((x&10)|(w[i-1]&5) for i,x in enumerate(w)),-1)
def history(w,n):
    past=future=w
    C={0:tuple(map(q,w))}
    for t in range(1,n+1):
        past=step(past,-1);future=step(future,1)
        if t==1:
            assert step(past,1)==w==step(future,-1)
        C[-t]=tuple(map(q,past));C[t]=tuple(map(q,future))
    return C
# Only calls to Y(i,t) for t >= 1 are available here.
def decoder(Y,i,n):
    def active(g,k,t):
        if g(k,t)!=1:return 0
        return int(g(k-1,t)==2)-int(g(k+1,t)==2)
    def L(g,k,t,d):
        if d==1:return g(k-1,t+1)-1
        return 2-g(k,t+1)
    def change(g,k,t):
        d=active(g,k,t)
        if not d:return 0
        a=L(g,k,t,d)
        assert a in (0,1)
        # Free radiation travels on the opposite port from the outgoing matter.
        velocity=a-1
        for r in range(1,n+1):
            h=k+r*velocity; u=t+r
            e=active(g,h,u)
            if e:
                b=L(g,h,u,e)
                f=1-b if e==1 else b
                l=f if d==1 else 1-f
                return l-a
        return None
    def prev(g,k,t):
        a=change(g,k,t)
        if a is None:return None
        b=change(g,k-1,t)
        if b is None:return None
        v=g(k,t)+g(k-1,t)-g(k-1,t+1)-a+b
        assert v in (0,1,2)
        return v
    z={}
    for k in range(i-2,i+2):
        z[k]=prev(Y,k,1)
        if z[k] is None:return None
    return prev(lambda k,t:z[k] if t==0 else Y(k,t),i,0)
def run(C,n,inds):
    N=len(C[0])
    stats=Counter()
    for i in inds:
        diff=C[1][(i-1)%N]-C[-1][i%N]
        Fs=[]
        for s in (1,-1):
            def Y(j,t):
                assert 1<=t<=n+2
                assert abs(j-i)<=n+4
                return C[s*t][(j+(t if s<0 else 0))%N]
            y=decoder(Y,i,n)
            if y is not None:
                assert y==C[-s][(i-(s<0))%N]
                Fs.append(Y(i-1,1)-y)
            else:
                Fs.append(0)
                stats['abstain_forward' if s>0 else 'abstain_reverse']+=1
        assert Fs[0]*Fs[1] in (0,-diff**2)
        stats['terms']+=1; stats['changed']+=int(bool(diff))
        stats['detected']+=int(Fs[0]*Fs[1]<0)
        stats['product']+=Fs[0]*Fs[1]
    return stats
def repeat(X,k):return tuple(map(int,X))*k
def main():
    test_local()
    res={'all_local_pairs':48,'exhaustive':{},'growing_controls':{}}
    for N in range(1,5):
        stats=Counter()
        for w in product(range(16),repeat=N):
            C=history(w,4)
            stats.update(run(C,2,range(N)))
        assert stats['terms']==N*(16**N)
        res['exhaustive'][N]=dict(stats)
    X='111121221121222212112212'
    Z='111212122111222121211222'
    for k in (1,4,16,64):
        N=24*k
        for tag,w in [('X',repeat(X,k)),('Z',repeat(Z,k)),
                ('ThueMorse',tuple(1+i.bit_count()%2 for i in range(N))),
                ('full16',tuple((i*i+(i//7)+i.bit_count())%16 for i in range(N))),
                ('constant',tuple(1 for i in range(N)))]:
            C=history(w,18)
            res['growing_controls'][tag+'_'+str(N)]={n:dict(run(C,n,range(N))) for n in (1,4,16)}
    print(json.dumps(res,indent=2,sort_keys=True))
if __name__=='__main__':main()
