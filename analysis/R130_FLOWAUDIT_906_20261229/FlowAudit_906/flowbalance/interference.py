"""Independent symbolic path sum for 906 with a compensated vacuum mode.
c1,s1=cos g,sin g, c2,s2=cos(g sqrt 2),sin(g sqrt 2), z=exp(-i s).
Terms of different histories with same names, occupations and symbolic factors added before squaring."""
from collections import defaultdict
from pathlib import Path
import sympy as w
import sys,math,csv
import second as q
import law
from itertools import product
I=w.I
c1,s1,c2,s2,z=w.symbols('c1 s1 c2 s2 z',real=True)
def ops(x,op,s):
    if op=='J':
        y=q.I(x)
        if q.R(y)>5 or abs(len(y)-len(x))!=1:yield x,w.Integer(1);return
        n=5-min(q.R(x),q.R(y))
        assert n in (1,2)
        yield x,(c1,c2)[n-1];yield y,-s*I*(s1,s2)[n-1];return
    if op=='N':
        yield x,z**(5-q.R(x));return
    for y,b in q.terms(x,op,s,.5):
        if op=='P':b=w.Rational(b.real)+I*w.Rational(b.imag)
        yield y,b
def reduce(a):
    f=w.expand(a)
    for c,ss in ((c1,s1),(c2,s2)):
        f=w.expand(f.replace(lambda a:a.is_Pow and a.base==ss and int(a.exp)>1,lambda a:(1-c*c)**(a.exp//2)*ss**(a.exp%2)))
    return w.factor(f) if len(f.args)<12 else w.expand(f)
def evaluate(a,s):
    return complex(a.subs({c1:math.cos(.5),s1:math.sin(.5),c2:math.cos(.5*math.sqrt(2)),s2:math.sin(.5*math.sqrt(2)),z:w.exp(-s*I)}).evalf())
def solve(s,rows,paths):
    q.r=law.Ring('906');v={q.r.start:(w.Integer(1),w.Integer(1))}
    for j in range(1,10):
        for op in ('NJIQPS'if s==1 else 'SPQIJN'):
            a=defaultdict(int);p=defaultdict(int)
            for x,(b,d) in v.items():
                for y,h in ops(x,op,s):
                    a[y]+=h*b;p[y]+=h*w.conjugate(h).subs(z,1/z)*d
            v={x:(w.expand(a[x]),w.expand(p[x])) for x in a}
        P=0;M=0;count=0
        for x,(b,d) in v.items():
            if len(x)>3:
                count+=1;P+=b*w.conjugate(b).subs(z,1/z);M+=d
                paths.append(dict(t=s*j,origin=repr([u for u,_ in x]),mask=law.word(x),amplitude=str(w.expand(b)),mixture=str(w.expand(d))))
        P=w.sympify(P);M=w.sympify(M)
        if s<0 and j<9:assert w.expand(P)==0
        rows.append(dict(t=s*j,paths=count,coherent=str(reduce(P)),mixture=str(reduce(M)),p=evaluate(P,s).real,mix=evaluate(M,s).real))
        print(s*j,count,reduce(P),reduce(M),flush=True)
if __name__=='__main__':
    rows=[];paths=[]
    for s in (1,-1):solve(s,rows,paths)
    for name,seq in [('exact_growth',rows),('growth_paths',paths)]:
        with (Path(sys.argv[1])/(name+'.csv')).open('w')as f:
            wri=csv.DictWriter(f,fieldnames=list(seq[0]));wri.writeheader();wri.writerows(seq)
