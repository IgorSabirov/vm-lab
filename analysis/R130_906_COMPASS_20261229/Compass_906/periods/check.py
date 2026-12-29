"""Finite certificate for the three reduced scattering matrices."""
import sympy as s
from pathlib import Path
from itertools import product
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'engine'))
import internal as u
r=u.r
I=s.I
for law,n,states in [('joint',1,'697BED'),('joint',2,'3FJ'),('plus',2,'3F7BJ'),('minus',2,'3F7BJ')]:
    m=s.zeros(len(states))
    for j,v in enumerate(states):
        x=r.initial('12' if v=='J' else v+'0'*(n-1))
        p={x:r.ONE}
        for _ in range(n):p=u.step(p,law,True,True,False,1)
        for z,(a,b) in p.items():
            w=u.word(z).replace('0','')
            c='J' if len(w)==2 else w
            m[states.index(c),j]+=(a+b*I)/4**n
    assert (m.H*m).applyfunc(s.expand)==s.eye(len(states))
    print(law,n,states,'matrix times 2')
    print(2*m)
    for j,v in enumerate(states):
        b=s.eye(len(states))[:,j]
        k=b
        for d in range(1,len(states)+1):
            b=(m*b).applyfunc(s.expand)
            if k.row_join(b).rank()==d:break
            k=k.row_join(b)
        sol=k.gauss_jordan_solve(b)[0]
        x=s.Symbol('x')
        pol=x**d-sum(t*x**i for i,t in enumerate(sol))
        print(v,s.expand(pol))
        assert any(y.as_real_imag()[0].is_integer==False or y.as_real_imag()[1].is_integer==False for y in sol)

def canon(z):
    i=next(i for i,(_,q) in enumerate(z) if q&5)
    return u.word(z[i:]+z[:i])
def project(n,v,law,steps):
    p={r.initial('12'+'0'*(n-2) if v=='J' else v+'0'*(n-1)):r.ONE}
    for _ in range(steps):
        p=u.step(p,law,True,True,False,1)
    out={}
    for z,(a,b) in p.items():
        w=canon(z)
        out[w]=out.get(w,0)+(s.Integer(a)+b*I)/4**steps
    return {k:s.expand(v) for k,v in out.items() if v!=0}

for law in ['joint','plus','minus']:
    classA='69DE'+('7B' if law=='joint' else '')
    classB='3FJ'+('' if law=='joint' else '7B')
    for n in range(1,21):
        if n%2==0:
            for c in classA+classB:
                q=project(n,c,law,n)
                assert q=={k+'0'*(n-2):v for k,v in project(2,c,law,2).items()}
                if c in classA:
                    x=r.initial(c+'0'*(n-1));p={x:r.ONE}
                    for j in range(1,4*n+1):
                        p=u.step(p,law,True,True,False,1)
                        assert (len(p)==1 and x in p)==(j==4*n)
                    assert p[x]==(4**(4*n),0)
        elif law=='joint':
            for c in '697BED':
                assert project(n,c,law,n)=={k+'0'*(n-1):v for k,v in project(1,c,law,1).items()}
print('All reduced blocks tested for n <= 20. Full named periods checked from meetings.')
