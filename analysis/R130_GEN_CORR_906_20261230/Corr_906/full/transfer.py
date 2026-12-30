from fractions import Fraction as F
import csv,math,sys,collections,json
from pathlib import Path
import sympy as sy
out=Path(sys.argv[1])
def read(k,w0=None,src='pauli.csv'):
    return {r['operator']:F(r['coefficient']) for r in csv.DictReader(open(out/src)) if int(r['k'])==k and (w0 is None or int(r['weight'])==w0)}
def weight(x):return 7-x.count('I')
def evolve(C,n):
    # i[T,P]/n, T=sum(XX+YY)/2
    r=collections.defaultdict(F)
    for w,v in C.items():
        for i in range(7):
            for a in 'XY':
                z=list(w);sgn=1;ph=0
                for j in (i,(i+1)%7):
                    b=w[j]
                    if b=='I':z[j]=a
                    elif a==b:z[j]='I'
                    else:
                        ph+=1;sgn*=1 if a+b in ('XY','YZ','ZX')else -1;z[j]=next(iter(set('XYZ')-{a,b}))
                if ph==1:r[''.join(z)]-=sgn*v/n
    return {w:v for w,v in r.items() if v}
def dot(x,y):return sum((a*y.get(w,0) for w,a in x.items()),F())
def calc(C):
    z=sy.Matrix([sy.I,1,-1-sy.I,sy.I,-1-sy.I])/sy.sqrt(7)
    ix=[19,37,42,73,84]
    M=sy.zeros(5)
    for j,q in enumerate(ix):
        for w,a in C.items():
            g=q;phase=1
            for u,b in enumerate(w):
                if b in 'XY':g^=1<<u
                if b in 'ZY' and (q>>u)&1:phase*=-1
                if b=='Y':phase*=1j
            if g in ix:M[ix.index(g),j]+=sy.Rational(a.numerator,a.denominator)*(int(phase.real)+sy.I*int(phase.imag))
    return sy.simplify((z.H*M*z)[0])
rows=[]
for k in [3,4,5,6,7]:
    C=read(k-1,k-1);D=read(k,k)
    A={w:v for w,v in evolve(C,k).items() if weight(w)==k}
    B={w:D.get(w,0)-A.get(w,0)for w in sorted(set(A)|set(D))}
    print('order',k,'strings',len(D),'from previous',len(A),'remainder',sum(v!=0 for v in B.values()),'ratio',collections.Counter(D.get(w,0)/v for w,v in A.items()).most_common(6))
    for w in sorted(set(A)|set(D)):
        rows.append([k,w,D.get(w,0),A.get(w,0),B.get(w,0)])
with open(out/'commutator.csv','w')as f:
    w=csv.writer(f);w.writerow(['order','word','total','spin_transfer','environment_residual']);w.writerows(rows)
w6=read(6,6);w7=read(7);H=evolve(w6,7);full=evolve(read(6),7)
print('result')
rows=[]
for l in range(1,8):
    part=lambda a:{k:v for k,v in a.items() if weight(k)==l}
    a,b,c=map(lambda q:calc(part(q)),[w7,H,full])
    rows.append([l,a,b,c,a-c]);print(rows[-1])
print('sum',*[sum(r[i]for r in rows) for i in range(1,5)])
with open(out/'support_on_z.csv','w')as f:
    w=csv.writer(f);w.writerow(['size','actual','spin_from6','spin_total','environment']);w.writerows(rows)
