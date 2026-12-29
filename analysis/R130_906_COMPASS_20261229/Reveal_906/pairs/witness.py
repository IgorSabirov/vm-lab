from pulse import *
def step(psi,law,d):
 if law=="G":
  L=lambda z: tuple((u,r.classical(c,d<0))for u,c in z)
  return {(L(r.qi(z)) if d>0 else r.qi(L(z),True)):(16*a,16*b) for z,(a,b)in psi.items()}
 return m.step(psi,law,True,d<0,False,2)
def ref(v,w,d):
 def contact(z):return tuple(sorted((u,c) for u,c in z if all(r.colors(c))))
 def act(z):
  y=r.geom(z)
  seen=lambda Z:{(c,u)for u,c in Z if c in (3,12)}
  b,a=seen(z),seen(y)
  return tuple(sorted([(1,k,u)for k,u in b-a]+[(-1,k,u)for k,u in a-b]))
 def bridge(z):
  before=r.geom(z) if d<0 else z
  return contact(z),contact(r.qi(z)),act(before)
 def hist(p,f):
  y=Counter()
  for z,x in p.items():y[f(z)]+=r.abs2(x)
  return y
 q=v if d>0 else w
 A=hist(q,bridge);I=Counter();T=Counter();C=Counter();U=Counter()
 for (_,__,actions),p in A.items():
  ix=tuple(t[:2]for t in actions);sg=tuple(s for s,k in ix)
  I[actions]+=p;T[ix]+=p;C[sg.count(1),sg.count(-1)]+=p;U[sg]+=p
 return (hist(w,lambda z:z),I,T,C,hist(v,lambda z:contact(r.qi(z)) if d>0 else contact(z)),
    hist(w,lambda z:contact(z)if d>0 else contact(r.qi(z))),A,U)
def chk(words,l,d,h):
 P=[{r.initial(word):r.ONE}for word in words]
 series=[];amps=[]
 for t in range(1,h+1):
  Q=[step(v,l,d)for v in P]
  assert dot(*Q)==O
  for v,q in zip(P,Q):
   assert sum(map(r.abs2,q.values()))==256**t
   assert step(q,l,-d)=={z:(a*256,b*256)for z,(a,b)in v.items()}
  R=[ref(v,q,d) for v,q in zip(P,Q)]
  series.append([l,d*t,*words,*[tv(*z)for z in zip(*R)]])
  P=Q
 return series
def check(out):
 rows=[]
 with (out/'focus.csv').open()as f:
  src=list(csv.reader(f))[1:]
 for law,d in product(('G','joint','plus','minus'),(1,-1)):
  new=chk(('906','D06'),law,d,H)
  vals=[[str(y)for y in x[:2]+x[4:]]for x in new]
  assert vals==[y for y in src if y[0]==law and int(y[1])*d>0]
  rows.extend(new)
 with (out/'phase_paths.csv').open()as f:
  paths=list(csv.DictReader(f))
 seen=set();select=[]
 for x in paths:
  key=(x['law'],x['d'],x['feature'])
  if x['off']and key not in seen:
   seen.add(key);select.append(x)
 for i,j,l,d in sorted(set((x['a'],x['b'],x['law'],int(x['d']))for x in select)):
  new=chk((i,j),l,d,H)
  for x in select:
   if (i,j,l,str(d))==(x['a'],x['b'],x['law'],x['d']):
    k=4+tags.index(x['feature'])
    assert new[int(x['hidden'])-1][4]==0 and new[int(x['hidden'])-1][k]==0
    assert new[int(x['on'])-1][k]>0 and new[int(x['off'])-1][k]==0
  rows.extend(new)
 save(out/'witness.csv','law t a b '+' '.join(tags),rows)
 print('verified',len(rows))
if __name__=='__main__':check(Path(sys.argv[1]))
