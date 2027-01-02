"""Count every post-first-rewrite ring by its preimage mass. Only cyclic length, no anchors chosen by the dynamics."""
from collections import Counter
def colour(c,law,sgn):
    u=c&15
    v=4*(u%4)+u//4
    if law=='G' and (u&5) and (u&10):
        v ^= u & (12 if sgn==1 else 3)
    return (c & 240) | v
def cost(a,b):
    if a in (3,12): return 2
    if (a,b) in ((1,2),(8,4)): return 0
    return 1
def slots(m,law,sgn,pattern):
    # For post-first-rewrite y, classify letters y[i] relevant to inverse-rewrite cost.
    # Require the second event to start at output index zero, including any seam crossing.
    sets=[set(range(256)) for i in range(m)]
    if sgn==1:
        pattern=[colour(c,law,-1) for c in pattern] # before colour
    mask=170 if sgn==1 else 85
    for i,c in enumerate(pattern):
        for j,test in [(i,mask),(i+1,255^mask)]:
            sets[j%m]={a for a in sets[j%m] if ((a if sgn==1 else colour(a,law,-1))^c)&test==0}
    return [Counter(x if x in (1,2,3,4,8,12) else -1 for x in s) for s in sets]
def count(m,n):
    total=Counter()
    for law in 'SG':
        for s in [1,-1]:
            for p in [(3,),(12,),(1,2),(8,4)]:
                pref=slots(m,law,s,p)
                # state = first, last letter classes, preimage cost on completed edges
                d={(a,a,0):k for a,k in pref[0].items()}
                for h in pref[1:]:
                    nxt=Counter()
                    for (first,a,degree),v in d.items():
                        for b,w in h.items():
                            new=degree+cost(a,b)
                            if new<=n:nxt[first,b,new]+=v*w
                    d=nxt
                for (first,a,degree),v in d.items():
                    r=degree+cost(a,first)
                    if 2<=r<=n:total[law,s,p,r]+=v
    return total
import sympy as sp
z=sp.symbols('z')
values=(1,2,3,4,8,12,-1)
T=sp.Matrix(7,7,lambda i,j:z**cost(values[i],values[j]))
def mask(d):
    return sp.diag(*(d[a] for a in values))*T
A=mask(Counter({a:250 if a==-1 else 1 for a in values}))
d=sp.factor((sp.eye(7)-A).det())
print('denominator',d)
# solve over rational functions, check polynomial cancellation by direct multiplication
P=(sp.eye(7)-A).inv().applyfunc(lambda t:sp.cancel(d*t))
assert ((sp.eye(7)-A)*P-sp.eye(7)*d).applyfunc(sp.expand)==sp.zeros(7)
assert all(t.is_polynomial(z) for t in P)
print('polynomial inverse after scaling, degree', max(sp.degree(t,z) for t in P))
def trace(law,s,p):
    k=len(p)+1
    total=0
    for m in range(1,k+1):
        block=sp.eye(7)
        for mask0 in slots(m,law,s,p): block=block*mask(mask0)
        if m==k:total+=sp.trace(block*P)
        else:total+=d*sp.trace(block)
    return sp.expand(total)
for law in 'SG':
    for s in [1,-1]:
        a,b,c,e=(trace(law,s,p) for p in [(3,),(12,),(1,2),(8,4)])
        num=sp.expand(a+b-c-e)
        print(law,s,num)
        print('degree',sp.degree(num,z),'limit*2^48',num.subs(z,sp.Rational(1,256))*2**48)
def test():
    import csv,sys
    from contextlib import redirect_stdout
    z_raw=Counter()
    for m in range(1,21):
        z_raw.update(count(m,10))
    for law in 'SG':
        for s in [1,-1]:
            for p in [(3,),(12,),(1,2),(8,4)]:
                generating=sp.Poly(trace(law,s,p),z)
                val=0
                for n in range(1,11):
                    val=256*val+generating.nth(n)
                    if n>=2:
                        assert val==z_raw[law,s,p,n]
    if len(sys.argv)>1:
        N=10
        rows=[['law','sign','n','denominator','split_3','split_C','minus_merge_12','minus_merge_84','d2']]
        with open(sys.argv[1]+'/transfer.log','w') as stream,redirect_stdout(stream):
            for n in range(2,N+1):
                val=[]
                for law in 'SG':
                    for s in [1,-1]:
                        a,b,c,d=(z_raw[law,s,p,n] for p in [(3,),(12,),(1,2),(8,4)])
                        v=a+b-c-d;val.append(v)
                        rows.append([law,s,n,256**n,a,b,-c,-d,v])
                        if n==6:print('events',law,s,[a,b,c,d])
                assert val[0]==val[1]
                from fractions import Fraction
                print(n,val,'net*2^48',Fraction((val[3]-val[2])*256**6,256**n),'defects',[Fraction(x*256**6,256**n)-y for x,y in zip(val,[3157285413375,3157285413375,2194709357055,3285098561280])])
        with open(sys.argv[1]+'/counts.csv','w',newline='') as stream:
            csv.writer(stream,lineterminator='\n').writerows(rows)
    print('Exact ring counts, n=2..10, all four signs/laws and four event types OK')
test()
