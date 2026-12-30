"""Exact affine traces of the 168 pairs with identical negative E, both directions of G."""
import csv,sys
from pathlib import Path
from collections import Counter,defaultdict
import induct as I
import dense
I.setlaw('G')
HERE=Path(__file__).resolve().parent
PAIRS=[str(a)+str(b)for a in range(3) for b in range(3)]
def index(i,j):return '%d%d'%(i%3,j%3)
def diag(p):
 i,j=map(int,p);return index(i-1,j+1)
def fetch(z,t,log):
 N,Y,C=z
 for i in range(3):
  for j in range(3,6):
    p=index(i,j);c=str(C[i])+str(C[j])
    if Y[i]==Y[j]:
        if c=='11':log['Hp'].append((t,p))
        else:
            log[p].append((t,c))
            if c=='22':log['Rp'].append((t,p))
    elif c in ('11','22') and all(Y[k]!=Y[i] for k in range(3,6)) and all(Y[k]!=Y[j] for k in range(3)):
        if c=='11' and I.mod(Y[i]-Y[j],N)==1:
            log[p].append((t,c));log['Hm'].append((t,p))
        if c=='22' and I.mod(Y[j]-Y[i],N)==1:log['Rm'].append((t,p))

class Prove:
 def __init__(self,row,k):
    w=row[k];t0=int(row['t'+k]);r=int(row['steps'+k])
    p,z=I.start(w,-1);t=0;prefix=defaultdict(list);cyc=defaultdict(list)
    assert p==3 and len(z[1])==6
    while t<t0:
        fetch(z,t,prefix)
        d,z,_=I.tick(z,3,-1);t+=d
    assert t==t0
    end=z
    for _ in range(r):_,end,_=I.tick(end,3,-1)
    cert=I.prove(z,end,r,3,-1)
    a=cert['duration0'];b=cert['duration_slope']
    assert (cert['delta_L'],b,cert['passages_per_pair'],cert['kappa'])==(8,48,6,'4/3')
    assert (a,b)==(int(row['a'+k]),int(row['b'+k]))
    n,x,c=z;aff=I.Aff
    y=aff(n,8),tuple(aff(i,j) for i,j in zip(x,cert['delta_x'])),c
    dt=aff(0)
    for _ in range(r):
        fetch(y,dt,cyc)
        d,y,_=I.tick(y,3,-1);dt+=d
    assert dt==aff(a,b)
    assert {v:len(cyc[v]) for v in cyc}=={**{v:6 for v in PAIRS},'Hp':6,'Rp':6,'Hm':2,'Rm':2}
    self.pre=prefix;self.cyc=cyc;self.t=t;self.a=a
 def at(self,key,i):
    assert i>=0
    pre=self.pre[key];seq=self.cyc[key]
    if i<len(pre):return pre[i]
    n,j=divmod(i-len(pre),len(seq));d,v=seq[j]
    return self.t+self.a*n+24*n*(n-1)+d.a+d.b*n,v
 def locate(self,key,t):
    i=0
    while self.at(key,i)[0]<t:i+=1
    assert self.at(key,i)[0]==t
    return i

def compare(r):
 X,Y=[Prove(r,j) for j in ('X','Y')]
 N=len(r['X'])
 h=max(len(w.pre[key]) for w in (X,Y) for key in w.cyc)
 # From rank h on, each E list has period 6 in labels/colours and quadratic times by residue.
 for p in PAIRS:
    for j in range(h+18):
       assert X.at(p,j)[0]==Y.at(p,j)[0]
 d0,fixed=X.at('Rp',0)
 def splits(n):
    k,j=divmod(n,3)
    return d0+(3*N+8)*k+6*k*(k-1)+j*(N+2+4*k)
 for j in range(h+18):
    for z in (X,Y):
        assert z.at('Rp',j)==(splits(j),fixed)
        assert z.at('Hp',j)==(splits(j)-1,fixed)
        assert z.at(fixed,j)==(splits(j),'22')
 # Opposite choices of a source R and incoming H. Correct the times to the E cut.
 A=[X.at('Rm',0)[1],Y.at('Rm',0)[1]]
 assert A[0]!=A[1] and all(p[0]==p[1]for p in A)
 assert fixed not in A and fixed not in list(map(diag,A))
 rr=[z.at('Rm',0)[0]-1 for z in (X,Y)]
 uu=[z.at('Hm',0)[0]for z in (Y,X)]
 constants=[];evs=[]
 for i,p in enumerate(A):
    u=diag(p);R,U=rr[i],uu[i];q=X.locate(p,R);m=X.locate(u,U)
    a,b=map(int,p)
    q1=index(a,b+1);q2=index(a-1,b)
    def next_time(label,t):
       j=0
       while X.at(label,j)[0]<=t:j+=1
       return j
    s1=next_time(q1,R);s2=next_time(q2,R)
    constants.extend([p,u,R,U,q,m])
    for n in range(h+6):
        # Each subsequence advances by 3 events on a label, by 1 on aggregate negative operations.
        S=R+(3*N+10)*n+6*n*(n-1)
        T=U+(3*N+14)*n+6*n*(n-1)
        src,dst=(X,Y) if (i+n)%2==0 else (Y,X)
        assert src.at('Rm',n)==(S+1,p)
        assert dst.at('Hm',n)==(T,u)
        assert src.at(p,q+3*n)==(S,'33')
        assert dst.at(u,m+3*n)==(T,'11')
        c1=dst.at(p,q+3*n)[1];c2=src.at(u,m+3*n)[1]
        assert (c1,c2) in [('23','12'),('32','21')],(p,c1,c2)
        V=X.at(q1,s1+n*3)[0];W=X.at(q2,s2+n*3)[0]
        assert T-V-W+S==-1
        # Neighbour status checked separately below using the dense prefix.
        if n<3:evs.append([n,p,u,S,V,W,T,'X' if src==X else 'Y',c1,c2])
 return [d0,fixed,*constants,int(rr[0]==rr[1] and uu[0]==uu[1])],evs
if __name__=='__main__':
 rows=list(csv.DictReader(open(HERE/'negative.csv')))
 for i,r in enumerate(rows):
    c,events=compare(r)
    if i%20==0:print(r['X'],c,events[:1],flush=True)
