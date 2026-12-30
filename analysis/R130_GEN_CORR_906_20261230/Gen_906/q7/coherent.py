from exact import *
# F at orders 0..4. Both input-side factors have to be of positive degree.
def gramf(a,b,j):
    return sum(x*b.get(key,0)*force(key[0],key[1])[j]*math.prod(map(math.factorial,key[2])) for key,x in a.items())
def fterm(order,j):
    term=zeros(L)
    for a in range(1,order):
        b=order-a
        K=Matrix([[gramf(u[a],v[b],j)for v in cols]for u in cols])
        term+=I**a*(-I)**b*K*Q(1,math.factorial(a)*math.factorial(b)*14**(1+order))
    return term
d={}
for k in [2,3,4]:
    f=[fterm(k,j)for j in range(3)]
    d[str(k)]={'force_matrices':[dump(j)for j in f]}
    assert all(fj==diag(*fj.diagonal()) for fj in f)
    for name,r in [('mixed',diag(*weights)),('max',high*high.H),('min',low*low.H)]:
        y=[simplify((op*r).trace()) for op in f]
        d[str(k)][name]=list(map(str,y))
        if name=='mixed':
            if k in (2,3):assert not any(y)
            else:
                c=sum(v**2 for v in y)/25
                d['mean10']=str(c);assert c>0
print([d[str(t)]['mixed'] for t in [2,3,4]],d['mean10'],float(c))
json.dump(d,open(out/'mean.json','w'),indent=2)
