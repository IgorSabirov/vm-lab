"""A clock shared at the initial cut gives a direction test. Distinct from thermodynamic time."""
from measure import *
def run(D):
 out=[]
 for n in range(1,5):
    hist=Counter();full=Counter()
    for i in range(16**n):
       w=f'{i:0{n}X}';z=dense.parse(w)
       p=sum(a!=None for m,a,b in z);r=sum(b!=None for m,a,b in z)
       start={(a,b) for m,a,b in z if a!=None and b!=None}
       if not start:continue
       both=[]
       for s in [1,-1]:
          u=z;first={}
          for t in range(8*n+8):
              y,u=dense.step(u,s)
              for a,b,_,_ in marks(y,s):
                  if (a,b) in start:first.setdefault((a,b),t)
              if len(first)==len(start):break
          assert len(first)==len(start)
          both.append(first)
       for x in start:
          f,b=(v[x]for v in both)
          assert f in (0,1)and b>=max(p,r)-1
          hist[p,r,f,b]+=1
          if p==r==n:full[f,b]+=1
    for t,j in sorted(hist.items()):out.append([n,*t,j])
    print(n,sum(hist.values()),sum(k for (p,r,f,b),k in hist.items()if max(p,r)>=3),sum(full.values()))
 rr=list(csv.DictReader(open(D/'pair22.csv')))
 c=Counter((int(r['positive'].split()[0]),int(r['negative'].split()[0]))for r in rr)
 assert max(f for f,b in c)==1 and min(b for f,b in c)==2
 assert Counter({(f,b):k for n,p,r,f,b,k in out if n==p==r==3})=={idx:3*k for idx,k in c.items()}
 write(D,'orientation','N A B first_positive first_negative pairs',out)
if __name__=='__main__':run(Path(sys.argv[1]))
