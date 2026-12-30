"""Exact test of a single involution on every ambiguous labelled entry, both time signs."""
from pathlib import Path
import sys,itertools,csv,math
sys.path.insert(0,'raw/audit')
import dense as d
from collections import Counter,defaultdict
d.law='G'
def rot(w,j):return w[j:]+w[:j]
def canon(w):return min(rot(w,j) for j in range(len(w)))
def word(z):return ''.join('%X'%m for m,a,b in z)
def geom(z):return ''.join(str(int(bool(m&5))+2*bool(m&10))for m,a,b in z)
def parse(w,b):
 return [(m,a,(b+j)%3 if j!=None else None)for m,a,j in d.parse(w)]
def anchor(x):return rot(x,next(i for i,(_,a,b)in enumerate(x)if a==0))
def inj(x,rule='120'):
 u=geom(x);n=len(x)
 pi=[1,0,2] if rule=='120'else [0,2,1]
 k=''.join(rule[i]for i in pi)
 which=[i for i in range(n)if rot(u,i)[:3]in (rule,k)]
 z=x[:]
 for i in which:
  for j in range(3):z[(i+j)%n]=x[(i+pi[j])%n]
 return z,which
def read(z):
 T=E=Y=0
 for i,(m,a,b)in enumerate(z):
  if a!=None and b!=None:
   T|=1<<(a*3+b)
   if m!=12:E|=1<<(a*3+b)
   if m&4 and m&2:Y|=1<<a
  l,j,k=z[(i+1)%len(z)]
  if m==8 and l==4:E|=1<<(j*3+b)
 return T,E,Y
def obs(z,Z):
 T,E,Y=read(z)
 w=word(z)
 return len(Z)-len(z),int(bool(Y&4)),int(bool(E&4))^int('7'in w)
def primitive(seq):
 n=len(seq)
 return next(tuple(seq[:i])for i in range(1,n+1)if n%i==0 and seq[:i]*(n//i)==seq)
def write(name,cols,rows):
 with open('results/'+name+'.csv','w',newline='')as f:
  c=csv.writer(f,lineterminator='\n');c.writerow(cols.split());c.writerows(rows)
def measures(r):
 w=r['word'];b=int(r['b']);period=int(r['period'])
 x=parse(w,b);v=x;G=[];C=[];H=[];K=[];code=[]
 for i in range(period):
  z=d.step(v,1)[1]
  G.append(canon(geom(v)));C.append(read(v)[:2]);H.append(''.join(sorted(word(v))))
  K.append(sum((m&5)==5 for m,a,j in v)+sum((m&10)==10 for m,a,j in v))
  a,y,e=obs(v,z);code.append(4*(3+a)+2*y+e)
  v=z
 assert anchor(v)==x
 assert bytes(primitive(code)).hex()==groups[r['group_id']]
 a,ix=inj(x)
 assert inj(a)[0]==x
 sign=0 if len(ix)!=1 else 1
 if sign:
  val=(len(d.step(a,1)[1]),len(d.step(a,-1)[1]))
 else:val=None
 return [int(r['group_id']),w,b,period,canon(w),primitive(G),primitive(C),primitive(K),primitive(H),len(ix),val,word(a)]
def main():
 global groups
 groups={r['group_id']:r['code_hex']for r in csv.DictReader(open('census/classes.csv'))}
 modes={'xor':(), 'xor_geom':(5,), 'xor_geom_clocks':(5,6),'xor_geom_clocks_n3':(5,6,7),'xor_geom_clocks_hist':(5,6,8)}
 summary=defaultdict(Counter);details=[];strict=[];best={};samples=defaultdict(list)
 for gid,R in itertools.groupby(csv.DictReader(open('census/ambiguous.csv')),lambda r:r['group_id']):
  V=list(map(measures,R))
  for name,index in modes.items():
   M=defaultdict(list)
   for w in V:M[tuple(w[i]for i in index)].append(w)
   for a in M.values():
    if len(a)<=1:continue
    s=summary[name];N=len(a);s['groups']+=1;s['starts']+=N
    if len(set(i[4]for i in a))==1:
     s['gauge_only']+=N;continue
    s['physical']+=N
    if name=='xor_geom_clocks_hist':
     strict.append((gid,len(a),*(v for x in a for v in x[1:4])))
    A=[x for x in a if x[9]==1]
    s['eligible']+=len(A)
    if len(set(i[4]for i in A))<2:continue
    s['tested_groups']+=1;s['tested_starts']+=len(A)
    if len(set(x[10]for x in A))==1:continue
    s['split_groups']+=1;s['split_starts']+=len(A)
    if len(A)==N and len(set(x[10]for x in A))==N:s['full_unique_groups']+=1;s['full_unique_starts']+=N
    if name=='xor':
     details.append((gid,N,len(A),len(set(x[10]for x in A)),len(set(i[4]for i in A))))
    for u,v in itertools.combinations(A,2):
     if u[10]==v[10]:continue
     score=(int(u[8]!=v[8]),int(u[7]!=v[7]),int(u[2]!=v[2]),int(len(a)!=2),len(a),len(u[1]),u[1],v[1])
     if name not in best or best[name][0]>score:best[name]=(score,u,v)
 cols='groups starts gauge_only physical eligible tested_groups tested_starts split_groups split_starts full_unique_groups full_unique_starts'
 assert all(len(row)==8 for row in strict)
 write('strict','group_id size X bX pX Y bY pY',strict)
 write('finer','passive '+cols,[(k,*[s[i]for i in cols.split()])for k,s in summary.items()])
 write('split','group_id size eligible noutputs distinct_physical',details)
 write('examples','passive group_id word b period hit lp lm',[(k,x[0],x[1],x[2],x[3],x[11],*x[10])for k,(q,u,v)in best.items()for x in (u,v)])
 for k,(q,u,v)in best.items():print(k,q,[(r[0:5],r[-3:])for r in (u,v)])
if __name__=='__main__':main()
