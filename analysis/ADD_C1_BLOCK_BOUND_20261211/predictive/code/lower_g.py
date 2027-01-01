"""Construct genuine merger-free words. Test by arc counts from physical positions."""
from fractions import Fraction as Q
from math import gcd
from law import readings,time_of
import csv,sys,json
from pathlib import Path
def make(p,q):
    g=gcd(p,q);a,b=p//g,q//g;P=p*q
    assert g>=2
    if min(a,b)==1:u0,v0=1,1
    else:
        u0=pow(b,-1,a);v0=(a*b+1-b*u0)//a
        assert 0<u0<a and 0<v0<b and b*u0+a*v0==a*b+1
    K=16*(P+1)
    Y=[K+4*K*b*j for j in range(p)]
    X=[3*K+4*K*a*i for i in range(q)]
    B=[sum(x<=y for x in X) for y in Y]
    F=lambda y:sum(b0 for y0,b0 in zip(Y,B) if y0<y)
    A=lambda x:sum(y<x for y in Y)
    alpha=sum(B)
    L=4*K*a*b*g+(a*b*g*(g-1)//2-alpha)%g
    beta=L+alpha-Q(P,2)
    U=lambda j:Y[j]+F(Y[j])-Q(q*j*j,2*p)-beta*j/p
    V=lambda i:-X[i-1]-F(X[i-1])+i*A(X[i-1])-Q(p*i*i,2*q)+beta*i/q
    def offsets(on_row,first,i):
        if on_row:
            u=i%a;s=(i-u)//a
            if u<u0:return int(first and s==0)
            return int(s in (0,1)) if first else int(s==0)
        v=(-i)%b;t=((i+v)//b)%g
        if v<v0:return int(t==0) if first else int(t in (0,g-1))
        return int(not first and t==1)
    def coords(first):
        y=[Y[j]+U(j%a)-U(j)+offsets(True,first,j) for j in range(p)]
        x=[X[i-1]-V((i-1)%b+1)+V(i)-offsets(False,first,i) for i in range(1,q+1)]
        assert all(z.denominator==1 and 0<=z<L for z in x+y)
        assert max(abs(z-z0) for z,z0 in zip(x+y,X+Y))<K//2
        return dict(a=list(map(int,y)),b=list(map(int,x)))
    return L,alpha,coords(True),coords(False)
def word(L,xy):
    w=bytearray(b'0'*L)
    for r,s in [('a',49),('b',50)]:
        for i in xy[r]:w[i]=s
    return w.decode()
def tail(rec,n):
    P=len(rec)
    u=n//P-3
    block=sorted(time_of(c,k) for c in rec.values() for k in range(u,u+9))
    s=n-u*P
    return block[s:s+2*P]
def check(p,q,out):
    g=gcd(p,q);P=p*q;a,b=p//g,q//g
    h=(a-1)*(b-1)+1
    M=P-g*(h-1)-1
    L,alpha,x,y=make(p,q)
    mu=(P-p-q+g)//2
    n=(2*(L+P)+3)*P+alpha-mu
    r1,r2=[tail(readings(word(L,z)),n) for z in (x,y)]
    diff=[j for j in range(P) if r1[j]!=r2[j]]
    assert diff[:2]==[g-2,g-1] and diff[-2:]==[g*h-2,g*h-1]
    j=diff[-1]+1
    assert r1[j:j+M-1]==r2[j:j+M-1] and abs(r1[j+M-1]-r2[j+M-1])==1
    data=dict(p=p,q=q,g=g,L=L,alpha=alpha,word1=x,word2=y,index=n,first=r1,second=r2,offset=j,shared=M-1)
    (out/f'p{p}_q{q}.json').write_text(json.dumps(data,indent=1)+'\n')
    return p,q,g,L,M,n+j,M-1,r1[j+M-1],r2[j+M-1]
if __name__=='__main__':
    dst=Path(sys.argv[1]);out=dst/'witnesses';out.mkdir(exist_ok=True)
    with (dst/'lower_g.csv').open('w') as f:
        w=csv.writer(f);w.writerow('p q gcd L M first_index shared next1 next2'.split())
        for p in range(2,13):
            for q in range(2,13):
                if gcd(p,q)>1:w.writerow(check(p,q,out))
