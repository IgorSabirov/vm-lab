"""Second transition engine, independent representation of the names.
Literal table for the two input columns at one lane. No analyst's coordinate projection."""
import sys,itertools,json
from pathlib import Path
from collections import defaultdict
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent/'cycle'/'alt'))
import law
import native as n
if not __debug__:raise RuntimeError()
def run(j):
    cols=(('A6040000','AE040000'),('A6050000','AE010000'))
    z=law.Ring(cols[0][0]*2)
    @lru_cache(None)
    def node(i):
        t,*a=z.names[i]
        if t=='atom':return ('atom',a[0])
        return ({'pair':'v','L':'l','R':'r'}[t],*(node(k) for k in a))
    def expand(state):return n.r.canon(tuple((node(k),m) for k,m in state))
    q={}
    for x,y in itertools.product(range(2),repeat=2):
        s=cols[j//2][x]+cols[j%2][y]
        q[tuple((k,int(m,16)) for k,m in enumerate(s))]=[(0,-2),(2,0),(0,2)][x+y]
    base=q.copy()
    ref=n.prepare(j,'code')
    out=[]
    for t in range(9):
        raw={expand(k):v for k,v in q.items()}
        assert raw==ref
        out.append(len(q))
        if t==8:break
        direction=1 if t<4 else -1
        nq=defaultdict(lambda:law.O)
        for x,a in q.items():
            for y,b in z.edges(x,'joint',direction):
                nq[y]=law.add(nq[y],law.mul(a,b))
        q={k:a for k,a in nq.items() if a!=law.O}
        ref=n.evolve(ref,direction==-1)
    assert q=={k:law.mul(v,(z.D**8,0)) for k,v in base.items()}
    return out
if __name__=='__main__':
    law.check_local()
    print(json.dumps([run(j) for j in range(4)]))

