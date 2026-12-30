"""Exact local dynamics from all 35 independent product kets of the three-particle sector."""
import numpy as np,sys,json,csv,math,itertools
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'full'))
from pauli import build
comb=math.comb
words=[m for m in range(128)if m.bit_count()==3]
name=lambda w:''.join(str(i+1)for i in range(7)if (w>>i)&1)
def prop(p):
    A,W,N,B,D=build(p,words)
    print(A.shape,A.nnz,flush=True)
    d=len(words)
    sizes=[sum(r<=k for r in D)*d for k in range(p+1)]
    X=[np.eye(d,dtype=np.int64)]
    for k in range(1,2*p+1):
        last=X[-1];size=sizes[min(k,2*p-k)]
        V=A[:size,:len(last)]
        if k<=p:
            assert int(abs(V).sum(axis=1).max())*int(np.abs(last).max())<2**63
            v=V@last
        else:
            v=np.zeros((size,d),object)
            r=V.tocoo()
            # Low-cost paths only, using arbitrary precision when climbing back.
            for j in range(0,len(r.data),4096):
                sl=slice(j,j+4096)
                np.add.at(v,r.row[sl],r.data[sl,None].astype(object)*last[r.col[sl]])
        X.append(v)
    print('amplitudes OK',flush=True)
    prob=np.zeros((d,d,p+1),object);nn=np.zeros((d,p+1),object)
    for m in range(p+1):
        for a in range(m+1):
            b=2*m-a
            l=min(len(X[a]),len(X[b]))
            mult=(-1)**(m+a)*comb(2*m,a)*(1+(a!=b))
            # Sum over matching (shape, mode occupations, word).
            for start in range(0,l,d*1024):
                sl=slice(start,min(start+d*1024,l))
                q=X[a][sl].astype(object)*X[b][sl]*W[sl,None]
                q=q.reshape(-1,d,d)
                prob[:,:,m]+=mult*q.sum(axis=0).T
                nn[:,m]+=mult*(q.sum(axis=1)*N[sl][::d,None]).sum(axis=0)
        assert np.all(prob[:,:,m].sum(1)==int(m==0))
    print('norm OK',flush=True)
    return prob,nn
def cumul(P):
    # Taylor data are scaled derivatives, even degrees only.
    p=P.shape[-1]-1
    def prod(a,b):
        q=np.zeros_like(a)
        for j in range(p+1):
            for u in range(j+1):q[:,j]+=comb(2*j,2*u)*a[:,u]*b[:,j-u]
        return q
    m={a:P[:,[i for i,w in enumerate(words)if w&a==a],:].sum(axis=1)for a in range(128)}
    k={}
    for a in range(1,128):
        r=m[a].copy();b=(a-1)&a
        while b:
            if b & (a&(-a)) and (a^b).bit_count()<=3:r-=prod(k[b],m[a^b])
            b=(b-1)&a
        k[a]=r
        if a.bit_count()>1:assert all(v==0 for v in r[:,0])
    return k
def frac(z):return [str(F(int(v),14**(2*j)*math.factorial(2*j)))for j,v in enumerate(z)]
def run(out,p):
    out.mkdir(exist_ok=True)
    pp,nn=prop(p)
    k=cumul(pp)
    with open(out/'series.csv','w')as f:
        w=csv.writer(f);w.writerow(['input','obs','sites','leading_found']+['t'+str(2*j)for j in range(p+1)])
        for i,word in enumerate(words):
            for obs,mask,q in [('N','field',nn[i])]+[('k'+str(a.bit_count()),name(a),k[a][i])for a in k if a.bit_count()>=2]:
                lead=next((2*j for j,v in enumerate(q)if v),None)
                w.writerow([name(word),obs,mask,lead,*frac(q)])
    with open(out/'probability_derivatives.json','w') as f:
        json.dump(dict(words=list(map(name,words)),P=pp.tolist(),N=nn.tolist()),f)
if __name__=='__main__':run(Path(sys.argv[1]),int(sys.argv[2]))
