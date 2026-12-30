"""Exact forward traces for arbitrary words of leaves U,V,W up to step 27."""
from itertools import product
from functools import lru_cache
from collections import defaultdict
import csv
from check import parse,evolve
from blind import U,V
W='494550'
def base(w):
    z=parse(w)
    return tuple(z[1:]+[(4,5,None)])
def reduce_ctx(table):
    while len(next(iter(table)))>0:
        d={}
        for x,state in table.items():
            t=x[:-1]
            if t in d and d[t]!=state:return table
            d[t]=state
        table=d
    return table
@lru_cache(None)
def advance(x,y):
    # x starts at B0. Relative labels for A in the next segment increment by five.
    z=list(x)+[(m,i+5 if i!=None else None,j+1 if j!=None else None) for m,i,j in y]+[(0,None,None)]
    u,_,_=evolve(z,1)
    a=next(i for i,g in enumerate(u)if g[-1]==0)
    b=next(i for i,g in enumerate(u)if g[-1]==1)
    return tuple(u[a:b])
def first(x):
    _,_,(T,E,op)=evolve(list(x)+[(0,None,None)],1)
    t=next((i for i,b in T),None)
    e=next((i for i,b in E),None)
    # if an outgoing merge with a vertex of the previous segment happens, it never counts as E.
    f=''.join('%X'%m for m,i,j in x)
    return (t,e,f[:2]if t==None and e!=None else f[0])
def prove():
    tab={c:base(i)for c,i in zip('UVW',(U,V,W))}
    rows=[];size=[]
    for t in range(28):
        d=reduce_ctx({x:first(v)for x,v in tab.items()})
        size.append((t,len(next(iter(tab))),len(tab),len(set(tab.values())),len(next(iter(d))),len(d)))
        for k,(a,e,f)in d.items():
            rows.append((t,k,a,e,f))
        # Every previous context is evaluated for each extension.
        tab=reduce_ctx({k+c:advance(z,tab[(k+c)[1:]])for k,z in tab.items()for c in 'UVW'})
        print(t,len(d),len(tab),len(set(tab.values())))
    return rows,size
if __name__=='__main__':
 rows,sizes=prove()
 for file,head,d in [('branch','j letters T E mask',rows),('complexity','j state_width contexts states log_width outputs',sizes)]:
    with open(file+'.csv','w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(d)
