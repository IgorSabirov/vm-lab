"""Radius-one pulses on a single occupied port. Permutation direction independent of evolution."""
from wait import *
def hit(z,bound,k=1):
 g=geom(z)
 out=z[:];mark=[]
 for i,c in enumerate(g):
  pair=g[i-1]+g[(i+1)%len(z)]
  if c not in '12' or pair not in ('00',bound):continue
  m,a,b=z[i];cy=(1,4,5)if c=='1'else (2,8,10)
  out[i]=(cy[(cy.index(m)+k)%3],a,b);mark.append(i)
 return out,mark
def check(w,v,kind,k):
 x,y=d.parse(w),d.parse(v)
 (a,p),(b,q)=[hit(z,kind,k)for z in (x,y)]
 assert len(p)==len(q)==1
 assert hit(a,kind,-k)[0]==x and hit(b,kind,-k)[0]==y
 assert geom(a)==geom(x) and geom(b)==geom(y)
 tx,ty=[(s*3)[(i-1)%len(s):(i-1)%len(s)+3] for s,i in ((w,p[0]),(v,q[0]))]
 h1=int(sorted(word(a))==sorted(word(b)))
 ans=[]
 for sign in (1,-1):
  u,r=a,b
  for n in range(1,65):
   u,r=take((u,r),sign)
   if len(u)!=len(r):break
  ans.append(n if len(u)!=len(r)else 0)
 return [kind,k,w,v,tx,ty,word(a),word(b),h1,*ans]
def main():
 ps=sorted(set((r['X'],r['Y'])for r in csv.DictReader(open('results/anon.csv'))))
 assert len(ps)==72
 for N in (9,10):
  for j in (0,1):
   groups=defaultdict(list)
   for a in csv.DictReader(open(f'results/front_{N}_{j}.csv')):groups[a['class']].append(a['word'])
   assert sorted(tuple(sorted(g))for g in groups.values())==ps
 rows=[];totals=[]
 for kind,k in itertools.product(('12','21'),(1,-1)):
  R=[check(w,v,kind,k)for w,v in ps];rows+=R
  for r in R:
   assert (r[-1]==0)==(r[-2]==0)==(tuple(sorted(map(canon,r[6:8]))) in ps)
  totals.append([kind,k,len(R),sum(r[4]==r[5]for r in R),sum(r[-3]for r in R),sum(bool(r[-2])for r in R),sum(bool(r[-1])for r in R),max(r[-2]for r in R),max(r[-1]for r in R)])
 print(totals)
 write('single','neighbors cycle X Y Xtriple Ytriple hitX hitY equal_histogram plus minus',rows)
 write('direct','neighbors cycle pairs identical_triples equal_histograms split_plus split_minus max_plus max_minus',totals)
if __name__=='__main__':main()
