"""Pair the two rays by the exact cyclic input. Signs are evaluated with integers."""
import csv,gzip,sys,collections
from fractions import Fraction as F
from pathlib import Path
base=Path(__file__).resolve().parent
out=Path(sys.argv[1]) if len(sys.argv)>1 else base/'data'
def rows(n):
 p=base/n
 with (gzip.open(p,'rt') if str(p).endswith('.gz')else open(p))as f:yield from csv.DictReader(f)
def write(fn,h,rr):
 with (out/fn).open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow(h.split());o.writerows(rr)
def sign(x):return (x>0)-(x<0)
def main():
 bounds=[2**i for i in range(6,19)]
 v={};P={};per=set()
 old={(r['word'],r['sign']):r for r in rows('review/previous/data/signed.csv') if r['law']=='G'}
 assert len(old)==44402
 for r,s in zip(rows('data/series.csv.gz'),rows('review/auditlong/data/G.csv.gz'),strict=True):
  assert all(r[k]==a for k,a in s.items())
  w=r['word'];b=int(r['sign']);o=old[w,r['sign']]
  if int(r['period']):per.add(w)
  for k,j in zip(('T','hold','incoming','J'),('raw','hold','in_merge','exits')):
   assert r[k+'256']==o[j],(w,b,k,r[k+'256'],o[j])
  P[w]=int(o['P'])
  assert w not in v or b not in v[w]
  arr=[]
  for t in bounds:
   L,S,M,T,H,I,J=[int(r[k+str(t)])for k in ['L','split','merge','T','hold','incoming','J']]
   assert L==len(w)+S-M and J==T-H+I and J>0
   assert L<=len(w)+(1 if b==1 else 2)*J+len(w)
   arr.append((L,J))
  v.setdefault(w,{})[b]=arr
 assert len(v)==22201 and len(per)==141
 cohorts=collections.defaultdict(dict);exact={}
 for r in rows('flowpair/data/paired.csv'):
  if r['no12']=='0':continue
  w=r['word'];a=sign(F(r['A']))
  if w in exact:assert exact[w]==a
  cohorts[r['cohort']][w]=a;exact[w]=a
 cohorts['combined']=exact
 print('exact sizes',[(k,len(x))for k,x in cohorts.items()])
 prev={};allSigns={};by=[];compare=[];flips=[];stable=collections.Counter()
 for i,t in enumerate(bounds):
  signs={};C=collections.Counter()
  for w,z in v.items():
   (a,j),(b,k)=z[1][i],z[-1][i]
   g=sign(a-b);f=sign((a-len(w))*k-(b-len(w))*j)
   signs[w]=f
   C['b',f]+=1;C['L',g]+=1
   C['opposite']+=g*f<0;C['unequal']+=g!=f
   C['counter']+=(a-b)*(j-k)<0
   if w in prev:C['flip']+=prev[w]*f<0;C['change']+=prev[w]!=f
   if 256 in allSigns:C['flip256']+=allSigns[256][w]*f<0;C['change256']+=allSigns[256][w]!=f
   if w in per:C['period_nonzero']+=f!=0
  prev=allSigns[t]=signs
  for label,E in cohorts.items():
   compare.append([t,label,len(E),sum(signs[w]==h for w,h in E.items()),sum(signs[w]*h<0 for w,h in E.items()),sum(signs[w]==0 and h!=0 for w,h in E.items()),sum(signs[w]!=0 and h==0 for w,h in E.items())])
  by.append([t,*[C[x,y]for x in ['b','L']for y in [1,-1,0]],*[C[x]for x in ['opposite','unequal','counter','flip','change','flip256','change256','period_nonzero']]])
 for w in sorted(v):
  signs=[allSigns[t][w]for t in bounds]
  seq=[x for x in signs if x]
  nf=sum(a*b<0 for a,b in zip(seq,seq[1:]))
  stable[nf]+=1;flips.append([w,P[w],int(w in per),exact.get(w,''),nf,*signs])
 print(by);print('strict sign changes ignoring zero',stable);print('matched',compare[-4:])
 write('windows.csv','time B_plus B_minus B_zero L_plus L_minus L_zero B_L_opposite B_L_differ longer_fewer_J opposite_last changed_last opposite_256 changed_256 periodic_B_nonzero',by)
 write('matched.csv','time group size correct opposite false_zero false_direction',compare)
 with gzip.GzipFile(str(out/'signs.csv.gz'),'wb',mtime=0)as f:
  f.write(('word,P,periodic,exact,flips,'+','.join(map(str,bounds))+'\n').encode())
  for r in flips:f.write((','.join(map(str,r))+'\n').encode())
def tails():
 C=collections.Counter()
 for r in rows('review/auditdiv/out/tails.csv'):
  if r['status']!='active':continue
  h,m,c=map(int,(r['h'],r['m'],r['c']))
  arr=list(map(int,r['turns'].split()))
  assert sum(arr)==h and len(arr)==m
  C[(c,h==m,len(set(arr))==1)]+=1
 print('T',C);write('multiplicity.csv','c h_equals_m constant_ell n',[[*k,v] for k,v in sorted(C.items())])
 sg={r['word']:int(r['S_G'])for r in rows('review/split_release/factorial/data/first.csv.gz')if r['sign']=='1'and r['V_G']=='0'}
 assert len(sg)==66 and all(sg.values())
 print('S/G on VG',min(sg.values()),max(sg.values()))
 write('SG_on_VG.csv','word first_length_difference',sorted(sg.items()))
if __name__=='__main__':tails();main()
