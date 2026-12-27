"""Carrier removal, single corrections, and 720-law control, no assigned colour-to-carrier map."""
from trajectories import *
from functools import lru_cache
def maskword(w):return ''.join('%X'%x for x in w)
def remove(z,l,k):
    return tuple((u,s if k not in row else s&~MASK[row.index(k)]) for (u,s),row in zip(z,l,strict=True))
def sequence(z,n,gated=True):
    words=[r.hx(z)]
    for t in range(n):
        z=r.layer(r.forward(z,EPS),gated or t!=0)
        words.append(r.hx(z))
    return words

@lru_cache(None)
def f(w):return r.word(r.forward(r.named(w),EPS))
@lru_cache(None)
def back(w):return r.word(r.backward(r.named(w),EPS))
def test(w,m,n):
    x=y=w
    inv=tuple(m.index(i)for i in range(16))
    for _ in range(n):
        x=tuple(map(m.__getitem__,f(x)))
        y=back(tuple(map(inv.__getitem__,y)))
        yield len(x),len(y)
def alternatives():
    mixed=[s for s in range(16) if T[0][s] and T[1][s] and T[0][s]!=T[1][s]]
    for perm in permutations(mixed):
        t=list(map(r.local,range(16)))
        for a,b in zip(mixed,perm):t[a]=b
        yield tuple(t)
def main():
    z0,l0,p=initial((4,6))
    assert p==(0,0,1)
    tables=list(alternatives())
    assert len(set(tables))==720
    base=tuple(map(r.local,range(16)))
    assert base in tables
    results={}
    for k in [None,0,1,2]:
        w=r.word(z0 if k is None else remove(z0,l0,k))
        key=maskword(w)
        ref=list(test(w,base,19))
        rejected=Counter()
        for a in tables:
            for t,(x,y) in enumerate(zip(test(w,a,19),ref),1):
                if x!=y:
                    rejected[t]+=1;break
        results[key]=[720-sum(rejected[j]for j in range(1,t+1))for t in range(20)]
        assert results[key][-1]==(1 if k is None else 720)
    ablations=[]
    z,l=z0,l0
    for t in range(19):
        y,ll,e,both=evolve(z,l,p,1,Counter())
        if both:
            c=observe(z,l,p);v=observe(y,ll,p)
            k=2
            j=both[0][0]; i=1-j
            active=lambda a,b:{a,b}=={1,2}
            eq0=int(c[i]==c[k]); eq1=int(v[i]==v[k])
            act0=int(active(c[i],c[k]));act1=int(active(v[i],v[k]))
            if act1!=act0 or eq1!=eq0:
                front=remove(z,l,j)
                cut=r.layer(r.forward(z,EPS),False)
                assert observe(cut,ll,p)[i]==v[i] and observe(cut,ll,p)[k]!=v[k]
                assert (c[i]==c[k])==(v[i]==observe(cut,ll,p)[k])
                assert active(c[i],c[k])==active(v[i],observe(cut,ll,p)[k])
                ablations.append(dict(t=t,pair=[i,k],helper=j,before=c,after=v,contact=e,
                    equality=[eq0,eq1],active=[act0,act1],original=sequence(z,3),
                    xor_off_once=sequence(z,3,False),without_helper=sequence(front,3)))
        z,l=y,ll
    # Validation of the anchors and of two counterexamples.
    assert ablations[0]['t']==1
    assert ablations[0]['original']==['1D','5E','13','40C']
    assert ablations[0]['xor_off_once']==['1D','56','19','4E']
    a=sequence(r.named((3,)),3);b=sequence(r.named((1,1,1)),6)
    return dict(survivors=results,interventions=ablations,two_carriers=a,three_parallel=b)
if __name__=='__main__':print(json.dumps(main(),indent=2))
