"""Compare actual G and joint. The S-control identity is verified off-line only."""
import sys, csv, pathlib, itertools, os
from collections import defaultdict,Counter
from fractions import Fraction as F
from functools import lru_cache
os.chdir(pathlib.Path(__file__).resolve().parent)
sys.path.insert(0,'in')
import law as l, dense
dense.law='G'
def initial(seed):
    p=[int(x,16) for x in seed]
    masks=[[a+b for a in ((1,4,5) if m&5 else (0,)) for b in ((2,8,10) if m&10 else (0,))] for m in p]
    return [tuple(enumerate(row)) for row in itertools.product(*masks)]
def canonical(word):
    return min(word[j:]+word[:j] for j in range(len(word)))
def check_gate():
    l.check_local()
    with open('local.csv','w') as dest:
        out=csv.writer(dest); out.writerow('mask sign G targets G_weight'.split())
        for m,s in itertools.product(range(16),[1,-1]):
            paths=l.gate(m,'joint',s)
            goal=l.gate(m,'G',s)[0][0]
            row={}
            for p,a in paths:
                for q,b in l.gate(l.S(p),'joint',s):
                    row[q]=l.add(row.get(q,l.O),l.mul(a,b))
            assert {q:a for q,a in row.items() if a!=l.O}=={goal:(16,0)}
            out.writerow([format(m,'X'),s,format(goal,'X'),len(paths),str(F(l.norm(dict(paths)[goal]),16))])
def check(seed,s,out,raw):
    starts=initial(seed)
    r=l.Ring(seed);assert len(starts)==len(set(starts))==729 and r.flux==(3,3)
    @lru_cache(None)
    def edges(x,d):
        return tuple(r.edges(x,'joint',d))
    def h(x,d):
        v=r.move(r.geom(x),1) if d==1 else x
        w=tuple((n,l.S(m)) for n,m in v)
        return l.rot(w if d==1 else r.geom(r.move(w,-1)))
    def g(x,d):
        (y,amp),=tuple(r.edges(x,'G',d)); assert amp==(r.D,0)
        p,q=dense.step(dense.parse(l.word(x)),d)
        assert canonical(l.word(y))==canonical(''.join('%X'%m for m,_,_ in q))
        return y
    def run(state,d,sub=False):
        acc={}
        for y,a in state.items():
            for z,b in edges(h(y,-d) if sub else y,d):
                acc[z]=l.add(acc.get(z,l.O),l.mul(a,b))
        return {z:a for z,a in acc.items() if a!=l.O}
    @lru_cache(None)
    def ords(x):
        return (tuple((n,bool(m&5),bool(m&10)) for n,m in x),
            tuple(m&k for n,m in x for k in (5,10) if m&k))
    def stats(j,gs,us):
        denom=r.D**(2*j); rho={}; ng=Counter()
        for i,(q,psi) in enumerate(zip(gs,us)):
            assert sum(l.norm(a) for a in psi.values())==denom
            assert l.counts(q)==r.flux and all(l.counts(p)==r.flux for p in psi)
            prob=F(l.norm(psi.get(q,l.O)),denom); ng[prob]+=1
            raw.writerow([seed,s,j,i,l.word(starts[i]),l.word(q),len(psi),str(prob)])
            for a,x in psi.items():
                for b,y in psi.items():
                    k=a,b
                    rho[k]=l.add(rho.get(k,l.O),l.mul(x,l.conj(y)))
        rho={k:v for k,v in rho.items() if v!=l.O}
        assert sum(l.norm(v) for v in rho.values())==729*denom**2
        assert len(set(gs))==729
        tv=Counter({x:denom for x in gs})
        imag=off=off6=im6=n6=0
        diffs=Counter()
        for (x,y),(a,b) in rho.items():
            assert rho[y,x]==(a,-b)
            if x==y:tv[x]-=a; continue
            imag+=b*b;off+=a*a+b*b
            geo,col=ords(x); ge2,co2=ords(y)
            if geo==ge2:
                d=sum(i!=j for i,j in zip(col,co2));diffs[d]+=1
                if d==6:
                    n6+=1;off6+=a*a+b*b;im6+=b*b
        divisor=729*denom**2 # normalize HS^2 by Tr(rho^2)
        assert sum(tv.values())==0
        out.writerow([seed,s*j,len(rho),str(F(sum(map(abs,tv.values())),2*denom*729)),
            ng[F(1)],ng[F(0)],str(sum(k*v for k,v in ng.items())/729),
            str(F(off,divisor)),str(F(imag,divisor)),*[diffs[d] for d in range(1,7)],
            str(F(off6,divisor)),str(F(im6,divisor))])
        print(seed,s*j,len(rho),n6,ng[1],ng[0],flush=True)
    gs=starts
    us=[{x:l.E} for x in starts]
    if s==1:stats(0,gs,us)
    for j in (1,2):
        new=[run(u,s) for u in us]; gs=[g(x,s) for x in gs]
        if j==1:
            assert all(run(u,s,True)=={z:(r.D**2,0)} for u,z in zip(new,gs))
            assert all(h(h(x,s),-s)==x for x in starts)
        stats(j,gs,new)
        us=new
    for j in (1,2):
        gs=[g(x,-s) for x in gs];us=[run(u,-s) for u in us]
    assert gs==starts and all(u=={x:(r.D**4,0)} for x,u in zip(starts,us))
    edges.cache_clear();ords.cache_clear()
if __name__=='__main__':
    assert __debug__
    check_gate()
    with open('audit.csv','w') as f,open('starts.csv','w') as fp:
        t=csv.writer(f); u=csv.writer(fp)
        t.writerow('pattern k nnz TV G_certain G_absent mean_PG off_sq_ratio imag_sq_ratio n1 n2 n3 n4 n5 n6 off6_sq_ratio imag6_sq_ratio'.split())
        u.writerow('pattern direction depth id input G joint_outputs P_G'.split())
        for seed in ('7BC','46980'):
            for sign in (1,-1):check(seed,sign,t,u);f.flush()
