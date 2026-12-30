"""Recount all recorded comparisons and audit regular points by direct recomputation."""
import sys,csv,math,itertools
from pathlib import Path
from collections import defaultdict,Counter
import twins as T
D=T.dense
out=Path(sys.argv[1])
D.law='G'
fam=[r['word']for r in csv.DictReader((out/'preimages.csv').open())]
# Count interventions with their correct multiplicity, incl. identical masks.
def mult(w):return math.prod(math.factorial(n)for n in Counter(w).values())
def census():
 for h in range(1,23):
  for c,w in zip('AB',T.base):
   u=T.shape(w); vs=[v for v in fam if not T.proof.match(T.shape(v),u)]
   ham=min(sum(x!=y for x,y in zip(w,v)) for v in vs)
   counts=[];dam=0
   for j in range(22):
    suffix=T.rot(w,j)[h:]
    counts.append(sum(T.rot(v,j)[h:]==suffix for v in vs)*mult(T.rot(w,j)[:h]))
    unchanged=sum(T.rot(u,k)[h:]==T.rot(u,j)[h:]for k in range(22))
    assert len({T.rot(u,k)for k in range(22)})==22
    dam+=math.factorial(h)-unchanged*mult(T.rot(u,j)[:h])
   yield (h,c,ham,22*math.factorial(h),dam,sum(counts),*counts)
T.table('widths.csv','width case min_hamming all damaged recovered '+' '.join('start'+str(j)for j in range(22)),census())
def audit(r,l):
 x,y=D.parse(r['word']),D.parse(r['kick'])
 s=int(r['sign'])
 metrics={name:[-1,-1,0,0] for name in ['length','shape','org','clock','tag']}
 for i in range(256):
  f,X=D.step(x,s);g,Y=D.step(y,s)
  t,e,k=T.showevents(f,s);u,h,j=T.showevents(g,s)
  m=len(t)==len(u) and len(e)==len(h) and Counter(a[0]for a in k)==Counter(a[0]for a in j)
  z=T.proof.match(T.proof.proj(x),T.proof.proj(y))
  q=T.label(x)==T.label(y)
  for name,yes in zip(['length','shape','org','clock','tag'],[len(x)==len(y),z,z and m,m,q and m and e==h]):
   tmp=metrics[name]
   if not yes:
    if tmp[0]<0:tmp[0]=i
    tmp[1]=i;tmp[3]=0
   elif tmp[0]>=0:
    tmp[3]+=1;tmp[2]=max(tmp[2],tmp[3])
   if i in (63,127,255):
    assert tmp[:3]==[int(r[f'{name}{i+1}_{suffix}']) for suffix in ('first','last','best')], (r,name,i,tmp)
  x,y=X,Y
 assert [len(x),len(y)]==[int(r[k])for k in ('Lref','Lkick')]
 return [l,r['word'],r['kick'],s,256,45,'OK']
summary=[];checks=[]
for law in ['G','S']:
 D.law=law
 c=defaultdict(Counter)
 cnt=Counter();covered=set()
 with (out/(law+'.csv')).open()as fd:
  for i,r in enumerate(csv.DictReader(fd)):
   w=r['word'];p=int(r['p']);s=int(r['sign']);n=len(w)
   assert (w,s) not in covered and w[0]<w[1] and r['kick']==w[1]+w[0]+w[2:]
   assert all(sum(bool(int(m,16)&k) for m in w)==p for k in [5,10])
   cnt[n,p,s]+=1;covered.add((w,s))
   for h in [64,128,256]:
    for name in ['org','shape','tag','length','clock']:
     row=c[s,h,name]
     first,last,best=(int(r[f'{name}{h}_{suffix}'])for suffix in ('first','last','best'))
     row['n']+=1;row['broken']+=first>=0;row['changed0']+=first==0;row['match']+=best>0
     row['fullhalf']+=0<=last<h//2;row['max']=max(row['max'],best)
   if i%3841==0 or i==92663:checks.append(audit(r,law))
 for (n,p,s),num in cnt.items():
  total=math.comb(n,p)**2*9**p
  def ways(x):
   return math.comb(n-2,x) if 0<=x<=n-2 else 0
  equal=(ways(p)*3**p+ways(p-2)*3**(p-1))**2
  assert num==(total-equal)//2
 assert len(covered)==92664 and len(cnt)==12
 for (s,h,name),v in c.items():summary.append((law,s,h,name,*[v[k]for k in ['n','broken','changed0','match','fullhalf','max']]))
T.table('small.csv','law sign window measure tested damaged damaged_at_zero any_return last_half_equal max_streak',summary)
T.table('independent.csv','law word kick sign steps checks status',checks)
print('verified',len(checks),'paired trajectories sampled and all coverage counts')
