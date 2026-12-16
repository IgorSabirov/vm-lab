from original import evolve,obs,fillings
from itertools import combinations
from collections import Counter
def gen(n,Z):
 q=3;f=[]
 for i in range(n):
    if i in Z:q=3-q;f.append('0')
    else:f.append('+' if q else '-')
 return (''.join(f),)*2
def status(n,Z):
 hits=set.intersection(*[set(r) for r in [evolve(x)[1] for x in fillings(gen(n,Z))]])
 if not Z<=hits: return '-'
 if all(evolve(x)[1]==Z for x in fillings(gen(n,Z))):return '+'
 return '~'
for n in range(3,23):
 print(n,''.join(status(n,{0,j}) for j in range(1,n//2+1)),flush=True)
for n in range(4,13):
 res={}
 for I in combinations(range(1,n),3):
    d=[b-a for a,b in zip((0,)+I,I+(n,))]
    if tuple(d)!=min(tuple(p[j:]+p[:j]) for p in [d,d[::-1]] for j in range(4)):continue
    res[tuple(d)]=status(n,{0,*I})
 print(n,'4z',len(res),[k for k,y in res.items() if y=='+'],[k for k,y in res.items() if y=='~'],flush=True)
