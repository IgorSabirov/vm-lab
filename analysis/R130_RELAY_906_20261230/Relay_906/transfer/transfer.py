"""Mixed passages defined by the actual two possible transfers of colour 3.
No controls enter the original G step. Run with python3 -B transfer.py."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'src' if (here.parent/'src/confirm.py').exists() else here.parent/'Roles_906/src'))
from confirm import *
if not __debug__: raise ValueError('assertions are required')
def save(name,header,rows):
 with (here/(name+'.csv')).open('w') as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(rows)
def string(p):return ''.join(map(str,p))
def mask(a,b):return verify.m(a,b)
def checkL():
 # Two directional colour transfers. Pre-I contact at step j is
 # the output of L_{j-1} in +, the input of L^{-1}_{j+1} in -.
 for s in (-1,1):
  transfers=[]
  for a in (1,2,3):
   for b in (1,2,3):
    u,v=verify.decode(dense.L([(mask(a,b),0,0)],s)[0][0])
    if (a==3)!=(b==3) and (u==3,v==3)==(b==3,a==3):
     transfers.append((a,b,u,v))
  assert sorted(transfers)==([(1,3,3,2),(3,1,2,3)] if s<0 else [(2,3,3,1),(3,2,1,3)])
def reverse(w,rows):
 r=induct.find(w,-1);E,I=body(r)
 assert r['kappa']=='6' and r['duration_slope']==r['delta_L']==6 and len(I)==6 and len(E)==9
 T=r['duration0'];n,u,c=r['state']
 f=(Aff(n,6),tuple(Aff(a,b) for a,b in zip(u,r['delta_x'])),c)
 t=Aff(r['anchor']);gaps=[]
 for _ in range(r['period_blocks']):
  m,x,col=f
  for i,j,k in instantaneous(f,-1)[1]:
   if k!='3':continue
   da=[mod(x[(i-l-1)%3]-x[(i-l)%3],m)for l in range(3)]
   db=[mod(x[3+(j+l)%3]-x[3+(j+l+1)%3],m)for l in range(3)]
   for d in da,db:
    assert sum(d)==m and all(v.b==2 for v in d) and [v%2 for v in d]==[1,0,0]
   gaps.append((t,(i,j),m,da,db))
  dt,f,_=tick(f,3,-1);t+=dt
 assert len(gaps)==3
 p=[v[1]for v in gaps]
 q=[v[0]+1 for v in gaps]
 q.extend([Aff(z.a+z.b+T,z.b+6) for z in q[:3]])
 used=[]
 for l,(z,(i,j),m,da,db) in enumerate(gaps):
  a=p[(l+1)%3];b=p[l-1]
  assert a==((i+1)%3,(j-1)%3)
  now=q[l];later=q[l+1]
  assert (z.a,z.b,i,j,'3')in I and(now.a,now.b,i,j,'C')in I
  assert (now.a,now.b,i,j,2,2)in E
  # The two transfer times result from spacings alone.
  t13=later-1-da[1];t31=later-1-db[1]
  assert t13==z+da[0]-db[2]and t31==z+db[0]-da[2]
  assert t13+t31==now+later+q[l+2]-q[l+3]
  assert t13-t31==db[1]-da[1]
  for u,v,bx,by,clock0 in [(b[0],a[1],1,3,t13),(a[0],b[1],3,1,t31)]:
   event=(clock0.a,clock0.b,u,v,bx,by)
   assert event in E
   used.append(event)
   assert clock0<later-1
   if l:assert q[l-1]<clock0
   else:assert q[2]<Aff(clock0.a+clock0.b+T,clock0.b+6)
  rows.append([w,l,string((i,j)),string(a),string(b),T,z.a,z.b,now.a,t13.a,t31.a,string((b[0],a[1])),string((a[0],b[1])),*[i.a for i in da+db],later.a-1])
 assert len(set(used))==6
 # Strictly increasing transfer streams, no accidental coincidences across phases.
 X13=[Aff(t,h) for t,h,i,j,x,y in E if (x,y)==(1,3)]
 X31=[Aff(t,h) for t,h,i,j,x,y in E if (x,y)==(3,1)]
 for L in [X13,X31]:
  assert len(L)==3 and [p.b for p in L]==[0,2,4]
 for l in range(3):
  for ta in [X13[l],X31[l]]:
   for b0 in [X13[(l+1)%3],X31[(l+1)%3]]:
    tb=b0 if l<2 else Aff(b0.a+b0.b+T,b0.b+6)
    assert ta<tb
 # E31 coincides exactly with own Y. Other E have Y=0.
 assert all((x>=2 and y%2==1)==((x,y)==(3,1))for _,_,_,_,x,y in E)
 return p,r,E,I
def forward(w,p,rows):
 r=induct.find(w,1);E,I=body(r)
 k=r['kappa'];g=r['delta_L'];h=r['passages_per_pair']
 assert (k,g,h)in [('9/4',36,16),('78/37',78,37)]
 counts=Counter((i,j)for a,b,i,j,m in I)
 assert set(p)=={x for x in counts if counts[x]==max(counts.values())}
 X=[[(a,b,i,j)for a,b,i,j,x,y in E if (x,y)==pair] for pair in [(1,3),(3,1)]]
 N=12 if k=='9/4' else 27
 for L in X:
  assert len(L)==len({(a,b) for a,b,_,_ in L})==N
  assert len(set((i,j)for _,_,i,j in L)-set(p))==6
  assert all((i,j)not in p for _,_,i,j in L)
 # Affine equal-time tests on both channels incl. exclusion of future coincidence.
 for l in range(1,len(E)):
  a,b,*_=E[l-1];u,v,*_=E[l];assert b<=v and (a!=u or b==v)
 simultaneous=len(set(v[:2]for v in X[0]) & set(v[:2]for v in X[1]))
 direction=[]
 for R in X:
  cnt=Counter((p.index(next(pair for pair in p if pair[1]==j))-p.index(next(pair for pair in p if pair[0]==i)))%3 for _,_,i,j in R)
  direction.extend([cnt[1],cnt[2]])
 assert 0 not in direction
 rows.append([w,k,r['anchor'],r['duration0'],r['duration_slope'],h,N,simultaneous,*direction])
 return r,E,I
def trit(words,rows):
 for s in (-1,1):
  timelines=[]
  for d,w in zip((-2,0,2),words):
   z=dense.parse(w);timeline=[]
   for t in range(120):
    f,v=dense.step(z,s)
    y=int(any(i==2 and m&6==6 for m,i,j in f))
    q=[string((i,j))for m,i,j in f if m==11]
    r=[string((i,j))for m,i,j in f if m==7]
    timeline.append((s*(len(v)-len(z)),y,int(bool(q)),int(bool(r))))
    rows.append([w,d,s,t,*timeline[-1],' '.join(q),' '.join(r)])
    z=v
   timelines.append(timeline)
  def time(fields,k):
   return next((t for t in range(120)if len({tuple(tuple(v[h]for h in fields)for v in r[:t+1])for r in timelines})>=k),-1)
  for fields in ((0,1),(2,),(0,1,2)):
   values=[time(fields,k)for k in (2,3)]
   assert values==(([-1,-1]if s==-1 else[50,59])if len(fields)==2 else ([8,10]if s==-1 else[5,7]))
   print(s,fields,values)
def main():
 checkL();data=list(csv.DictReader((here/'seeds.csv').open()))
 reps={r['representative']for r in data}
 assert len(data)==210 and len(reps)==17
 W=['10A0000480000000050200000','10A0000004800000050200000','10A0000000048000050200000']
 tab=[];plus=[];sample=[];sym={}
 for w in [r['word']for r in data]+W:
  p,r,E,I=reverse(w,tab)
  sym[w]=sum(v[9]==v[10] for v in tab[-3:])
  if w in W:
   d=(-2,0,2)[W.index(w)]
   assert r['anchor']==0 and r['duration0']==29
   assert [(a,b,m) for a,b,i,j,m in I]==[(j,2*l,c) for l,u in enumerate((1,10,21)) for j,c in ((u-1,'3'),(u,'C'))]
   assert [(a,b) for a,b,i,j,x,y in E if i==2 and (x,y)==(3,1)]==[(1,0)]
   assert [(a,b) for a,b,i,j,x,y in E if (x,y)==(1,3)]==[(1,0),(10-d,2),(19+d,4)]
  if w in reps or w in W or w=='7BC':
   F,_,_=forward(w,p,plus)
   if w in W:assert F['kappa']=='9/4'
   assert sym[w]*plus[-1][6]==3*plus[-1][7]
 assert all(sym[r['word']]==sym[r['representative']] for r in data)
 trit(W,sample)
 print('orbits',Counter(sym[w]for w in reps),'cuts',Counter(sym[r['word']] for r in data))
 save('reverse','word phase current next past T z slope C q13 q31 pair13 pair31 u_A v_A w_A u_B v_B w_B next_z',tab)
 save('forward','word kappa anchor T slope h transfers13 simultaneous to_plus_13 to_minus_13 to_plus_31 to_minus_31',plus)
 save('three','word d sign j D Y2 Bmask mask7 actor13 actor31',sample)
if __name__=='__main__':main()
