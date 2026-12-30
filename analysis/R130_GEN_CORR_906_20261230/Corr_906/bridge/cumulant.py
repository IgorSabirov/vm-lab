"""Order-six connected function on native moving labels. No prior phase or state restriction."""
import itertools as it
from collections import defaultdict
from math import factorial
from bridge_check import *
from fractions import Fraction as Fr
def colour(v):
    return v&1|((v&4)>>1)
def tag_order(seed):
    return tuple((t,k) for _,a,b in dense.parse(seed)
        for t,k in (('A',a),('B',b)) if k is not None)
def roll(x,s,ids):
    tags={}
    for m,a,b in x:
        if a is not None:tags['A',a]=colour(m)
        if b is not None:tags['B',b]=colour(m>>1)
    assert len(tags)==6
    return tuple(tags[k] for k in ids)
def summed(seed):
    r=l.Ring(seed);starts=initial(seed);D=729*r.D**2
    ids=tag_order(seed)
    c={}; seen={}; negative=Counter(); rho_neg={}
    for x in starts:
        a=dense.parse(l.word(x))
        b=dense.Q(dense.I(a),1)
        b0=r.move(r.geom(x),1)
        assert [v for n,v in b0]==[m for m,i,j in b]
        names={n:(i,j)for (n,v),(m,i,j)in zip(b0,b)}
        wave=list(r.edges(x,'joint',1))
        force=len(r.geom(x))-len(x)
        m=[b for n,b in x]
        assert force==sum(t in (3,12) for t in m)-sum((t,v) in ((1,2),(8,4)) for t,v in zip(m,m[1:]+m[:1]))
        for y,z in wave:
            tag=tuple((n,names[n]) for n,v in y)
            key=tuple((n,bool(v&5),bool(v&10))for n,v in y)
            assert seen.setdefault(key,tag)==tag
            colors=roll([(v,*names[n])for n,v in y],1,ids)
            assert c.setdefault(y,colors)==colors
        for y,z in wave:
            for yy,zz in wave:
                a1=(c[y],c[yy])
                pair=l.mul(z,l.conj(zz))
                total[a1]=l.add(total.get(a1,l.O),pair)
                mixed[a1]=l.add(mixed.get(a1,l.O),scale(pair,force))
        neg=list(r.edges(x,'joint',-1))
        for y,z in neg:
            for yy,zz in neg:
                k=(y,yy)
                rho_neg[k]=l.add(rho_neg.get(k,l.O),l.mul(z,l.conj(zz)))
        g=next(r.edges(x,'G',-1))[0]
        assert g not in negative
        negative[g]=r.D**2
    assert {k:v for k,v in rho_neg.items() if v!=l.O}=={(g,g):(q,0)for g,q in negative.items()}
    assert len(negative)==729
    assert sum(a for (x,y),(a,b) in total.items()if x==y)==D
    return D,len(seen)
def partitions(q):
    if not q:yield ();return
    bit=q&-q
    for p in partitions(q^bit):
        yield (bit,)+p
        for i in range(len(p)):yield p[:i]+(p[i]|bit,)+p[i+1:]
def scale(a,c):return a[0]*c,a[1]*c
def f(z,d):return tuple(str(Fr(v,d))for v in z)
def cumulants(m,D,width):
    cap=(1<<width)-1
    k={}
    for q in range(1,cap+1):
        h=q.bit_count()
        v=scale(m[q],D**(h-1))
        bit=q&-q;a=(q-1)&q
        while a:
            if a&bit:
                v=l.add(v,scale(l.mul(k[a],m[q^a]),-D**((q^a).bit_count()-1)))
            a=(a-1)&q
        k[q]=v
    for target,ct in [(63,203),(127,877)]:
        ps=tuple(partitions(target));assert len(ps)==ct
        mob=l.O
        for p in ps:
            v=l.E
            for a in p:v=l.mul(v,m[a])
            h=len(p);mob=l.add(mob,scale(v,D**(target.bit_count()-h)*(-1)**(h-1)*factorial(h-1)))
        assert mob==k[target]
    return k
def calc(seed,write,orders):
    total.clear();mixed.clear();D,ngeo=summed(seed)
    moment={}; weighted={}; available=set()
    for mat,acc in [(total,moment),(mixed,weighted)]:
        for (x,y),v in mat.items():
            if v==l.O:continue
            key=tuple((a,b) if a!=b else None for a,b in zip(x,y))
            acc[key]=l.add(acc.get(key,l.O),v)
            available.update(z for z in key if z)
    # All other off-diagonal local units have zero joint moments whenever present.
    assert available<={(1,3),(3,1)}
    assert moment[(None,)*6]==(D,0)
    observed={}
    for keys in it.product([(1,3),(3,1)],repeat=6):
        def cut(q):return tuple(key if (q>>i)&1 else None for i,key in enumerate(keys))
        m={q:(weighted if q&64 else moment).get(cut(q),l.O)for q in range(1,128)}
        k=cumulants(m,D,7)
        for q in range(1,128):
            a=(bool(q&64),cut(q));v=(m[q],k[q])
            assert observed.setdefault(a,v)==v
        write.writerow([seed,''.join(str(a)for a,b in keys),''.join(str(b)for a,b in keys),*f(m[63],D),*f(k[63],D**6),*f(m[127],D),*f(k[127],D**7)])
    import math
    for mode in (False,True):
        for d in range(1,7):
            vals=[(q,k) for (a,keys),(q,k) in observed.items() if a==mode and sum(x is not None for x in keys)==d]
            assert len(vals)==math.comb(6,d)*2**d
            exact=math.comb(6,d)*6**d
            n=sum(k!=l.O for q,k in vals)
            mi=sum(k[1]!=0 for q,k in vals)
            raw=sum(q!=l.O for q,k in vals)
            sq=Fr(sum(l.norm(k)for q,k in vals),D**(2*(d+int(mode))))
            orders.writerow([seed,1,ngeo,int(mode),d,exact,raw,n,mi,str(sq)])
            orders.writerow([seed,-1,'',int(mode),d,exact,0,0,0,0])
            print(seed,'mode',mode,'n_colours',d,'raw/cumulant/imag',raw,n,mi,'norm2',sq)
total={};mixed={}
if __name__=='__main__':
    with open('cumulants.csv','w') as o,open('counts.csv','w') as p:
        w=csv.writer(o);v=csv.writer(p)
        w.writerow('pattern x y moment_real moment_imag connected_real connected_imag Dmoment_real Dmoment_imag Dconnected_real Dconnected_imag'.split())
        v.writerow('pattern k geometries_or_blank mode_factorized n_ports tested nonzero_raw nonzero_connected nonzero_imag_connected norm2'.split())
        for seed in ['7BC','46980']:
            calc(seed,w,v)
