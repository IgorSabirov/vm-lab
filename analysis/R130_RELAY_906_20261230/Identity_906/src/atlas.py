from aliases import *
from itertools import product
import induct,clock
induct.setlaw('G')
def canonical(z):
    i=next(i for i,(_,a,b)in enumerate(z)if a==0)
    return tuple(z[i:]+z[:i])
def labels(w,a=0,b=0):
    return [(m,(i+a)%3 if i!=None else None,(j+b)%3 if j!=None else None)for m,i,j in dense.parse(w)]
def growing():
    return [r['word'] for r in csv.DictReader(open('inputs/classify.csv'))if r['sign']=='1'and not r['period']]
def log(w,h):
    bank=defaultdict(list)
    for s in (1,-1):
        z=dense.parse(w)
        for j in range(h):
            y,z=dense.step(z,s)
            t=j if s>0 else -j-1
            for i,k,*_ in marks(y,s):bank[3*i+k].append(t)
    return [sorted(bank[i])for i in range(9)]
def rename(p,a,b):return 3*((p//3-a)%3)+(p%3-b)%3
def trace(w,b=0):return w+str(b)
def name(p):return str(p//3)+str(p%3)
def keyset(PS):return ' '.join(map(name,PS))
def emit(n,fields,rows):
    with open('out/'+n+'.csv','w')as f:
        d=csv.writer(f,lineterminator='\n');d.writerow(fields.split());d.writerows(rows)
