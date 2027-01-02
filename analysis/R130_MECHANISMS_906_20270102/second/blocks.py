"""Exact E[(L2-L1)/n] for n>=6 by counting contiguous output blocks of
the first rewrite, using the same port reduction as check_ensemble.py.
For each k=2,3 we count all length-k substrings from their first output
letter. Each such window intersects 1..k disjoint input blocks. A block
is exactly a split 1->2, merge 2->1, or untouched 1->1. At most 2*k source
letters are specified including any needed outside neighbours, since
a neighbour test only applies at an untouched endpoint. If there is a
single untouched block with two outside tests, k must be 1 (excluded).
Thus n>=6 suffices: for each source start the same iid probabilities apply.
"""
from check_ensemble import *
from fractions import Fraction as F
def chunks():
    for s in states:
        yield (s,),split.get(s,(s,)),weight[s]
    for pair,m in merge.items(): yield pair,(m,),1
blocks=list(chunks())
def windows(k,n=6):
    def extend(source,out,w,prefix):
        if len(source)>n:return
        if len(source)==n:
            if (source[-1],source[0]) in merge:return
            yield (out+(prefix+out)*k)[:k],w*256**(6-n)
            return
        if len(out)>=k:
            l=int(source[0] in (Y,V))
            r=int(source[-1] in (X,U))
            # Include only exterior continuations that preserve the boundary blocks.
            d=len(source)+l+r
            assert d<=6
            if n-len(source)==1:
                # Single unsampled symbol cannot be either forbidden value.
                # The two forbidden values, if both exist, differ.
                yield out[:k],w*(256-l-r)*256**(6-n)
            else:
                yield out[:k],w*255**(l+r)*256**(6-d)
        else:
            for src,dst,w0 in blocks:
                if (source[-1],src[0]) in merge: continue
                yield from extend(source+src,out+dst,w*w0,prefix)
    for src,dst,w0 in blocks:
        for i in range(len(dst)):
            yield from extend(src,dst[i:],w0,dst[:i])
def map2(x,y):
    # (+S,-S,+G,-G)
    a,b,w,q=x
    c,d,u,v=y
    f=Gp if c*b else S
    m=Gm if a*b else S
    h=Gm if c*d else S
    return ((S[c],S[b],u,q),(S[a],S[d],w,v),(f[c],f[b],u,q),(m[a],h[d],w,v))
tbl={(x,y):map2(x,y) for x,y in product(states,repeat=2)}
def exact(k,n=6):
    count=0
    sums=[0]*4
    for z,weight_here in windows(k,n):
        count+=weight_here
        a=tbl[z[0],z[1]]
        if k==2:
            for j in range(4): sums[j]+=(a[j] in split)*weight_here
        else:
            b=tbl[z[1],z[2]]
            for j in range(4): sums[j]+=((a[j],b[j]) in merge)*weight_here
    assert F(count,256**6)==1+F(255,32768)
    return [F(s,256**6) for s in sums]
if __name__=='__main__':
    expected={2:[1472,1472,1022,1528],3:[564564,564564,392442,587424]}
    for n in range(2,7):
        A=exact(2,n); B=exact(3,n)
        print('n =',n if n!=6 else '6 and above')
        print('splits',A,'merges',B)
        M=[a-b for a,b in zip(A,B)]
        print('means per original site (+S,-S,+G,-G)',M,[float(m) for m in M])
        print('G gap exact',M[-1]-M[-2],float(M[-1]-M[-2]))
        totals=[m*256**n*n for m in M]
        assert all(m.denominator==1 for m in totals)
        print('totals',list(map(int,totals)))
        if n in expected: assert expected[n]==totals
