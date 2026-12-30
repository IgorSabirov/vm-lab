"""One local clock. The phase of the cut is retained or removed explicitly."""
from measure import *
def run(D):
 records={}
 for w,s in product(words,(1,-1)):
    z=dense.parse(w);hits={p:[] for p in q}
    for t in range(300):
       y,z=dense.step(z,s)
       for i,j,a,b in marks(y,s):hits[i,j].append(t)
       if min(map(len,hits.values()))>=5:break
    assert min(map(len,hits.values()))==5
    for pair,v in hits.items():records[w,s,pair]=tuple(v[:5])
 rows=[];cross=[];full=[]
 for w in words:full.append([w,*[' '.join(map(str,records[w,s,(2,2)]))for s in (1,-1)]])
 for P in (pool,words):
    for mode in modes:
       for w in ('7BC','B7C'):
          for count in range(1,6):
             def key(v):return tuple(records[v,s,(2,2)][:count] for s in sgn[mode])
             match=[x for x in P if key(x)==key(w)]
             rows.append([len(P),mode,w,count,' '.join(map(str,records[w,1,(2,2)][:count]))if mode!='-'else '',' '.join(map(str,records[w,-1,(2,2)][:count]))if mode!='+'else '',len(match),' '.join(match)])
    for a,b in q:
       for m,n in product(range(1,4),repeat=2):
          def key(w):
             t=tuple(-1-u for u in records[w,-1,(a,b)][:m][::-1])+records[w,1,(a,b)][:n]
             diff=lambda t:tuple(y-x for x,y in zip(t,t[1:]))
             return t,diff(t),diff(diff(t))
          vals={v:key(v) for v in P}
          for w in ('7BC','B7C'):
             sizes=[sum(vals[v][i]==vals[w][i]for v in P)for i in range(3)]
             cross.append([len(P),w,str(a)+str(b),m,n,*[' '.join(map(str,y))for y in vals[w]],*sizes])
 write(D,'single','pool mode word hits plus minus candidates matched_words',rows)
 write(D,'crossing','pool word pair negative positive times gaps D n_times n_gaps n_D',cross)
 write(D,'pair22','word positive negative',full)
if __name__=='__main__':run(Path(sys.argv[1]))
