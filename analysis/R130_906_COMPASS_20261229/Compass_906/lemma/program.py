"""One A, b B. Full named dynamics. Verify heralded word amplitudes exactly."""
import json,sys
from pathlib import Path
from itertools import product
from collections import defaultdict
import law as L
from law import O,E,mul,add,norm
if not __debug__:raise ValueError("Enable assertions")
C=(1,4,5)
def predict(word,c):
    # Denominator 4 per W, unit denominator per S. Include the amplitude of the B filter.
    x=[E if j==c else O for j in range(3)]
    a=(-1,-1);b=(-1,1)
    for op in word:
        u,v,w=x
        if op=='S':x=[v,u,w]
        else:x=[mul(a,z) for z in (add(mul(a,v),mul(b,w)),mul((2,0),u),add(mul(b,v),mul(a,w)))]
    return x
def simulate(word):
    T=len(word);N=T+2;b=word.count('W')
    x0=[0]*N
    for t,op in enumerate(word,1):
        if op=='W':x0[-t]=10
    ring=L.Ring('1'+''.join('%X'%i for i in x0[1:]))
    den=ring.D**T
    geometries=set();peak=0;maxN=N
    for c in range(3):
        x0[0]=C[c]
        states={tuple(enumerate(x0)):E}
        for t in range(T):
            nxt=defaultdict(lambda:O)
            for z,u in states.items():
                for y,v in ring.edges(z,'minus',1):
                    nxt[y]=add(nxt[y],mul(u,v))
            states={z:u for z,u in nxt.items() if u!=O}
            peak=max(peak,len(states))
            maxN=max(maxN,max(map(len,states)))
        assert sum(map(norm,states.values()))==den**2
        actual=[O]*3
        for y,v in states.items():
            assert L.counts(y)==(1,b)
            if not all((m&10) in (0,10) for u,m in y):continue
            geometries.add(tuple((u,m&10,bool(m&5)) for u,m in y))
            assert len(y)==N
            out,=[C.index(m&5) for u,m in y if m&5]
            actual[out]=add(actual[out],v)
        assert len(geometries)==1
        assert sum(map(norm,actual))*2**b==den**2
        assert [mul(v,(4**b,0)) for v in actual]==[mul(v,(den,0)) for v in predict(word,c)]
    return dict(word=word,b=b,denom_probability=2**b,peak=peak,largest_ring=maxN)
if __name__=='__main__':
    L.check_local()
    rows=[simulate(''.join(w))for t in range(1,7)for w in product('SW',repeat=t)]
    print(json.dumps(dict(verified=len(rows),tests=rows),sort_keys=True,indent=1))
