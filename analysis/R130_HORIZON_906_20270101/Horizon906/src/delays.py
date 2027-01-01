"""Sharp support delays with either moving or fixed control."""
from proof import R, F, B, H, supp, P, product, json
if not __debug__:
    raise RuntimeError("Enable assertions")

def initial(w):
    return (*R.charge(w),H(w))
def static(n):
    abc=sorted(set(P(range(16))))
    words=list(product(abc,repeat=n))
    def key(w):return supp(w),initial(w)
    controls={}
    for w in words:
        if F(w)==w:controls.setdefault(key(w),w)
    best=0
    pair=None
    for w in words:
        k=key(w)
        if k not in controls:continue
        y=w
        t=0
        while True:
            y=F(y)
            t+=1
            if supp(y)!=k[0]:
                if t>best:
                    best=t
                    pair=[R.out(w),R.out(controls[k])]
                break
            if w==y:break
    return dict(n=n,max_finite_delay=best or None,pair=pair)

def trace(a,b,horizon):
    x,y=map(R.read,(a,b))
    assert initial(x)==initial(y)
    rows=[]
    for t in range(horizon+1):
        sa,sb=map(supp,(x,y))
        assert (sa==sb)==(t<horizon)
        rows.append([t,R.out(x),R.out(y),R.out(sa),R.out(sb)])
        x,y=F(x),F(y)
    return dict(M_C_R_H=initial(R.read(a)),rows=rows)

def family(L):
    x=(4,)+(6,)*(L-1)+(8,)
    y=(4,)+(6,)*(L-1)+(4,)
    assert initial(x)==initial(y)==(L-1,0,L+1,0) and F(y)==y
    w=x
    for t in range(L+1):
        assert tuple(j for j,v in enumerate(w) if not v)==(() if t<L else (0,))
        w=F(w)
    assert w==x and not B(x)[0]
    return dict(L=L,moving=R.out(x),fixed=R.out(y),charges=initial(x))

if __name__=='__main__':
    data=dict(ordered_control=[static(n) for n in range(1,6)],moving=trace('16219','21926',45),
              fixed=trace('12386','11199',18),delay_family=[family(i) for i in [*range(1,33),64,128,256]])
    print(json.dumps(data,indent=2))
