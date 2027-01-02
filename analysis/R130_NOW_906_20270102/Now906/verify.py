from bridge import triplets,x,t,expand,cancel
from phase import tables
from windows import local,term
from sympy import Rational
from pathlib import Path
from collections import Counter
import sys
import platform,numpy,sympy

print("Python",platform.python_version(),"NumPy",numpy.__version__,"SymPy",sympy.__version__)
def check(law,q):
    w,(b0,b1,b2,b3)=triplets(law,q)
    a=q+2*(t-1)
    d=1/t-1
    W=cancel(x**2*w+x**3*(d*b3+(b0+d*x*b1+d*d*x*x*b2)/(1-x*a-2*d*x*x)))
    assert not cancel(W.subs(t,1)) and not cancel(W.diff(t).subs(t,1))
    D=cancel(W.subs(t,x))
    C=cancel(3*W.diff(t,2).subs(t,1))
    l=256 if q==256 else 16
    B=223 if l==256 else 7
    G=int(law=='G')
    assert not cancel(D-G*x*(1-x)**2*(1-x+B*x*x+x**3)/(1-q*x))
    assert not cancel(C-G*6*x*x*(1-3*x+(B+3)*x*x)/(1-q*x))
    X,wts=local(law,q==256)
    cube=sum((1 if i==j==0 else (3 if i*j==0 else 6))*term(X,wts,i,j)
             for i in range(3) for j in range(3))
    assert cube==cancel(C*(1-q*x)).subs(x,Rational(1,q))
    if q==256:
        assert cancel(D*(1-q*x)).subs(x,Rational(1,q))==G*Rational(1090389204225,2**48)
        assert cube==G*Rational(97491,2**30)
    for m in (2,3):
        if q!=256:continue
        obs=iid[law,m]
        exact=sum(k*(p*t**f-f*t**p) for (p,f),k in obs.items())/m
        assert not cancel(exact-W.series(x,0,4).removeO().expand().coeff(x,m))
    print("ok",law,q,"C3",cube,"delta2",cancel(D*(1-q*x)).subs(x,Rational(1,q)))
iid,ph={},{}
for line in Path('check.log').read_text().splitlines():
    if not line.startswith('cell '):continue
    _,typ,law,n,p,f,v=line.split()
    (iid if typ=='iid' else ph).setdefault((law,int(n)),Counter())[int(p),int(f)]=int(v)
for n in range(2,16):
    for law,T in tables(n).items():assert ph[law,n]==T
print("ok pair tables 2..15 S,G; iid tables at n=2,3 for both laws")
for law in 'SG':
    for q in (16,256):check(law,q)
print("PASS")
