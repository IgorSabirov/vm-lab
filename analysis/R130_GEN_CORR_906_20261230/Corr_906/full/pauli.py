"""Exact projected Taylor coefficients on a whole seven-site tensor product.
A matrix entry of X[k] is <final|(14 H)^k|start> in the unnormalised creation basis.
"""
import numpy as np, scipy.sparse as sp
from pathlib import Path
import math,itertools as it,json,sys,csv,functools
from fractions import Fraction as F
from collections import Counter,defaultdict
src=Path(__file__).resolve().parent.parent/'inputs'
rim=tuple(tuple(x)for x in json.load(open(src/'rewiring_positions.json'))[0]['first_ring'])
zero=(0,0,0)
ds={v for v in it.product((-1,0,1),repeat=3) if sum(x*x for x in v)==2}
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
@functools.cache
def nextg(r):
    v=[]
    for j in range(7):
        x,y=r[j-1],r[(j+1)%7]
        if sub(x,y)not in ds:continue
        for d in sorted(ds):
            u=add(x,d)
            if u in r or sub(y,u)not in ds:continue
            rr=r[:j]+(u,)+r[j+1:]
            v.append((1<<j,tuple(sub(z,rr[0])for z in rr)))
    return v
def graph(depth):
    B=[(rim,zero)];I={B[0]:0};D=[0]
    for i,(r,n) in enumerate(B):
        if D[i]==depth:continue
        for y in [(g,n) for _,g in nextg(r)]+[(r,add(n,e))for e in ((1,0,0),(0,1,0),(0,0,1))]:
            if y not in I:I[y]=len(B);B.append(y);D.append(D[i]+1)
    return B,I,D
def build(depth,words,freeze=False):
    B,I,D=graph(depth);d=len(words)
    oc=np.array([[(w>>j)&1 for j in range(7)] for w in words],int)
    pos={w:i for i,w in enumerate(words)}
    pair=[(i,pos[w^(1<<j)^(1<<((j+1)%7))]) for i,w in enumerate(words)for j in range(7) if oc[i,j]!=oc[i,(j+1)%7]]
    yr=[];yc=[];v=[];norm=[];N=[]
    def link(i,j,what):
        a=np.flatnonzero(what)
        yr.extend(i*d+a);yc.extend(j*d+a);v.extend(what[a])
    for i,(r,n) in enumerate(B):
        for a,b in pair:
            yr.append(i*d+a);yc.append(i*d+b);v.append(14)
        norm.extend([math.prod(map(math.factorial,n))]*d)
        N.extend([sum(n)]*d)
        if sum(n):link(i,i,np.full(d,14*sum(n)))
        if not freeze:
            for bit,rr in nextg(r):
                k=I.get((rr,n))
                if k is not None:link(i,k,7*oc[:,bit.bit_length()-1])
        force=oc@(7*np.array(r)-np.sum(r,axis=0))
        for mu in range(3):
            u=list(n);u[mu]+=1;k=I.get((r,tuple(u)))
            if k is not None:
                link(k,i,force[:,mu]);link(i,k,force[:,mu]*u[mu])
    size=len(B)*d
    A=sp.csr_matrix((np.array(v,dtype=np.int64),(yr,yc)),shape=(size,size))
    W=sp.diags(norm,format='csr',dtype=np.int64)
    assert (W@A-A.T@W).nnz==0
    return A,np.array(norm),np.array(N),B,D
def decomp(U,k,den):
    # O = i^(k mod 2) U / den. Pauli action i^#Y (-1)^(z.b) |b xor x>.
    parity=np.array([(-1)**i.bit_count() for i in range(128)],np.int64)
    b=np.arange(128)
    wal=parity[b[:,None]&b[None,:]]
    vals=U[b[:,None]^b[None,:],b[None,:]]
    assert int(np.abs(vals).max())*128<2**63
    T=vals@wal
    assert np.array_equal(T@wal,128*vals)
    for x,z in zip(*np.nonzero(T)):
        x=int(x);z=int(z)
        word=''.join('IXZY'[((x>>i)&1)+2*((z>>i)&1)]for i in range(7))
        p=(k%2-(x&z).bit_count())%4
        assert p in [0,2]
        yield k,(x|z).bit_count(),word,F(int(T[x,z])*(1-p),128*den)
def analyze(out,freeze=False):
    d=128;A,W,N,_,_=build(3,list(range(d)),freeze)
    print(A.shape,A.nnz,flush=True)
    X=[sp.eye(A.shape[0],d,dtype=np.int64,format='csr')]
    for j in range(1,7):
        assert int(abs(X[-1]).max())*int(abs(A).sum(axis=1).max())<2**63
        X.append(A@X[-1])
    rows=[];bt=[]
    for k in range(1,8):
        Q=np.zeros((128,128),np.int64);den=math.factorial(k)*14**k
        bound=0
        for a in range(1,k):
            b=k-a;sgn=(-1)**(b+k//2);mult=math.comb(k,a)
            # i^(a-b)=(-1)^b i^k
            ix=np.intersect1d(X[a].nonzero()[0],X[b].nonzero()[0]);ix=ix[N[ix]>0]
            if len(ix)==0:continue
            u=X[a][ix].toarray();v=X[b][ix].toarray();wt=W[ix]*N[ix]
            cap=int(abs(u).max())*int(abs(v).max())*int(wt.max())*len(ix)
            assert cap<2**63
            P=(u.T*wt)@v
            bound+=int(abs(P).max())*mult
            assert bound<2**63
            Q+=P*(sgn*mult)
        assert np.array_equal(Q.T,(-1)**k*Q)
        if not freeze and k>=4:
            f='odd.json' if k==7 else 'certificate.json'
            old=json.load(open(src/f))['order'+str(k)]
            for i,a in enumerate([19,37,42,73,84]):
                for j,b in enumerate([19,37,42,73,84]):
                    s=old[i][j].replace('I/','1/').replace('*1/','/')
                    assert F(int(Q[a,b]),den)==F(s),(k,i,j,s)
        if k in (6,7)and not freeze:np.savetxt(out/('numerator%d.csv'%k),Q,fmt='%d',delimiter=',')
        t=list(decomp(Q,k,den));rows+=t
        h=Counter(x[1]for x in t)
        for size in range(8):
            bt.append([k,size,h[size],sum(z**2 for _,m,_,z in t if m==size),den])
        print(k,h,flush=True)
    for name,header,table in [('pauli','k,weight,operator,coefficient',rows),('spectrum','k,weight,count,squared_norm,denominator_raw',bt)]:
        with open(out/(name+('_freeze' if freeze else '')+'.csv'),'w')as f:
            w=csv.writer(f);w.writerow(header.split(','));w.writerows(table)
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True)
    analyze(out);analyze(out,True)
