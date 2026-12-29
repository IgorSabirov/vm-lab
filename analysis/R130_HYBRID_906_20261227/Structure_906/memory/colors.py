"""Fixed palette S on both ports at the PREVIOUS time. Unknown colours equal empty.
No extra occupancy mask. Rotation of both ports together. Forward R130 B+ only.
This is one observation of one slice, not a union over multiple palettes.
"""
from check_memory import starts, rot, K, F, charge, graph_check, defaultdict
from itertools import combinations
import json

def main():
    groups=defaultdict(list)
    for z in starts:
        w=bytes(int(c,16) for c in z)
        charges=charge(w)
        for t in range(1,9):
            v=F(w)
            groups[K(v),charges].append((z,t,w))
            w=v
    pairs=[tuple(rows) for rows in groups.values() if len(rows)>1]
    assert len(pairs)==334 and all(len(pair)==2 for pair in pairs)
    g=defaultdict(set)
    for (_,_,x),(_,_,y) in pairs:
        a,b=K(x),K(y)
        g[a].add(b)
        g[b].add(a)
    assert graph_check(g)['components']==302
    results={}
    # Input code s = A + 2*B with A,B in {0,1,4,5} in the ordinary mask convention.
    for n in range(4):
        for colors in combinations((1,2,3),n):
            def visible(s):
                c=(0,1,4,5).index(s)
                return s if c in colors else 0
            table=bytes(visible(s&5)+2*visible((s>>1)&5)for s in range(16))
            def observe(w):return rot(bytes(table[x] for x in w))
            missed=[]
            for (z,t,x),(u,j,y) in pairs:
                if observe(x)==observe(y):
                    missed.append(dict(Z1=z,t1=t,Z2=u,t2=j,
                                       prior1=fmt(rot(x)),prior2=fmt(rot(y)),
                                       observed=fmt(observe(x)),charges=charge(x)))
            results[''.join(map(str,colors)) or 'empty']=dict(count=len(missed),example=next(iter(missed),None))
    assert [v['count'] for v in results.values()]==[324,171,152,158,95,58,40,0]
    print(json.dumps(results,indent=2))

def fmt(w):return ''.join('%X'%x for x in w)
if __name__=='__main__':main()
