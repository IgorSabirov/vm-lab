"""Sharp finite delays conditioned on extra initial data, and an equal-multiset family."""
import sys,itertools,json
from pathlib import Path
here=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(here/'inputs/Horizon/Horizon906/src'))
sys.path.insert(0,str(here/'charges'))
import rings as R
from classify import parity, counts, F, Q, D
if not __debug__: raise RuntimeError("Enable assertions")
def support(w):return sum(int(bool(x))<<i for i,x in enumerate(w))
def pi5(w):return (*counts(w),parity(w))
def bits(w):return tuple(sum((x>>k)&1 for x in w)for k in range(4))
def pack(g,x,y):
    return [R.out(g),R.out(x),R.out(y)]
def family(n):
    g=R.read('2'+'0'*(n-2)+'1')
    u=R.read('4'+'6'*(n-3)+'C8')
    v=R.read('4'+'6'*(n-3)+'8C')
    assert pi5(u)==pi5(v)==(n-3,0,n+1,0,(n-1)%2)
    assert sorted(u)==sorted(v) and bits(u)==bits(v) and all((x&3)==(y&3) for x,y in zip(u,v))
    out=[]
    for s,t in [(1,n if n%2==0 else 2*n),(-1,1)]:
        z,y=(g,u),(g,v)
        for k in range(t):
            assert z[0]==y[0] and len(z[0])==n
            if s==1:
                assert [j for j,x in enumerate(z[1]) if not x]==([0] if k%n==n-1 else [])
                assert [j for j,x in enumerate(y[1]) if not x]==([0] if k%n==n-2 else [])
            for idx,a in enumerate((z,y)):
                b=R.step(a,s)
                assert R.canonical(R.step(b,-s))==R.canonical(a)
                if idx==0:z=b
                else:y=b
        assert (len(z[0]),len(y[0]))==(n+1,n)
        out.append([s*t,*map(R.out,z),*map(R.out,y)])
    return dict(n=n,start=pack(g,u,v),charges=pi5(u),first_length_differences=out)
def delay(sign):
    words=list(itertools.product((0,1,2,3,4,6,8,9,12),repeat=5))
    index={x:i for i,x in enumerate(words)}
    step=[index[F(w) if sign>0 else R.D(R.Q(w,-1),-1)] for w in words]
    for w in words:
        y=words[step[index[w]]]
        assert (R.D(R.Q(y,-1),-1) if sign>0 else F(y))==w
        z=R.D(tuple(map(R.mir,w)),-1)
        assert support(w)==support(z)
        assert pi5(w)[0]==pi5(z)[0]
    masks=[support(w) for w in words]
    def tags(w):
        a=pi5(w)
        return (0,a[:4],a,a+bits(w),tuple(sorted(w))+(a[1],a[4]),tuple(sorted(w))+tuple(x&3 for x in w)+(a[4],))
    keys=list(map(tags,words))
    labels=['none','MCRH','MCRHPi','MCRHPi_rail_totals','multiset_C_Pi','multiset_low_at_each_site_Pi']
    state=list(range(len(words)))
    history=masks.copy()
    result={}
    for t in range(1,100):
        state=[step[i] for i in state]
        nxt=[(h<<5)+masks[i] for h,i in zip(history,state)]
        # For a pair to first split at t it must agree on its initial tag and full previous history.
        if len(set(nxt))==len(set(history)):break
        buckets={}
        for i,k in enumerate(history):buckets.setdefault(k,[]).append(i)
        for group in buckets.values():
            if len(group)<2 or all(nxt[j]==nxt[group[0]] for j in group):continue
            for j,label in enumerate(labels):
                if result.get(label,[0])[0]==t:continue
                seen={}
                for i in group:
                    k=seen.setdefault(keys[i][j],i)
                    if nxt[i]!=nxt[k]:
                        result[label]=[t,R.out(words[k]),R.out(words[i]),pi5(words[k]),pi5(words[i])]
                        break
        history=nxt
    else:raise RuntimeError('No stabilization')
    assert result['none'][0]==t-1
    return dict(sign=sign,first_stable_comparison=t,stable_classes=len(set(nxt)),max_with_witness=result)
if __name__=='__main__':
    forward,back=delay(1),delay(-1)
    assert forward['stable_classes']==back['stable_classes']
    assert forward['first_stable_comparison']==back['first_stable_comparison']
    print(json.dumps(dict(family=[family(n) for n in [*range(3,34),65,129,257]],n5=[forward,back]),indent=2))
