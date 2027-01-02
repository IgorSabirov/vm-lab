"""Exact count of the second increment by the conserved numbers of upper A and B ports.
No sampling. Byte x=upper+16*lower. Independent enumeration of preimages of a second event.
"""
import sympy as sp
from collections import Counter
import csv
from pathlib import Path
out=Path(__file__).resolve().parent
x,y=sp.symbols('x y')
joins={(1,2):3,(8,4):12}
div={v:k for k,v in joins.items()}
left=dict((v,u) for u,v in joins)
right=dict(joins.keys())
def tag(a):
    return int(bool(a&5)),int(bool(a&10))
def mon(a):
    i,j=tag(a)
    return x**i*y**j
def pre(a,law):
    b=a&15
    s=(b>>2)|(b&3)<<2
    if law=='G' and (b&5) and (b&10): s^=b&3
    return (a&240)|s
def events(law,sign,r):
    Q=r*(1+3*x)*(1+3*y)
    pool=[((u,),div.get(u,(u,))) for u in range(16*r)]+[(k,(v,)) for k,v in joins.items()]
    for goal in [(3,),(12,),(1,2),(8,4)]:
        if sign==1:
            L,R=170,85
            src=[pre(u,law) for u in goal]
            cv=lambda u:u
        else:
            L,R=85,170
            src=goal
            cv=lambda u:pre(u,law)
        masks=[(L,src[0]&L)]+([(255,src[0]&R|src[1]&L)] if len(src)==2 else [])+[(R,src[-1]&R)]
        counter=Counter()
        def visit(word,k):
            if k>=len(masks):
                i,j=map(sum,zip(*(tag(u) for u in word)))
                a=left.get(word[0],0); b=right.get(word[-1],0)
                assert len(word)+bool(a)+bool(b)<=6
                counter[i,j,len(word),a,b]+=1
                return
            for raw,em in pool:
                if word and (word[-1],raw[0]) in joins:continue
                for off in range(1 if word else len(em)):
                    if all((cv(u)&mask)==target for u,(mask,target) in zip(em[off:],masks[k:])):
                        visit(word+raw,k+len(em)-off)
        visit((),0)
        val=0
        for (i,j,d,a,b),c in counter.items():
            term=c*x**i*y**j*Q**(6-d-bool(a)-bool(b))
            if a: term*=Q-mon(a)
            if b: term*=Q-mon(b)
            val+=term
        yield sp.expand(val)
def test(r):
    Q=r*(1+3*x)*(1+3*y)
    sums={}
    for law in 'SG':
        for s in (1,-1):
            a,b,c,d=events(law,s,r)
            sums[law,s]=(a+b,c+d)
            v=a+b-c-d
            print('r=',r, law,s,'total',v.subs({x:1,y:1}))
        u,v=[sp.expand(a-b) for a,b in zip(sums[law,-1],sums[law,1])]
        w=sp.expand(u-v)
        if law=='S':assert u==v==0
        else:
            for name,val in [('splits',u),('joins',v),('gap',w)]:
                print(name,'total',val.subs({x:1,y:1}),'factored',sp.factor(val))
            a,b=1+3*x,1+3*y
            R={16:4,1:1}[r]
            F=Q**3-x*y*R*(a+b)*Q-x**2*y**2*(Q-1)
            assert all(t>0 for t in sp.Poly(F,x,y).coeffs())
            assert len(sp.Poly(F,x,y).terms())==16
            assert sp.expand(w-x*y*(Q-1)**2*F)==0
            assert sp.expand(u-x*y*(Q-1)*Q**4)==0
            tab=sp.Poly(w,x,y)
            with (out/('N6_r%d.csv'%r)).open('w',newline='') as f:
                cw=csv.writer(f)
                cw.writerow(['m/k',*range(7)])
                for i in range(7):
                    row=[tab.nth(i,j) for j in range(7)]
                    print(i,row)
                    cw.writerow([i,*row])
            if r==16: assert w.subs({x:1,y:1})==1090389204225
if __name__=='__main__':
    test(16); test(1)
