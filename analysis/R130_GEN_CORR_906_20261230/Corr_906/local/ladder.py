"""All disjoint balanced ladder words, with an explicit trace over the environment.
Every entry is the coefficient of (it/14)^k/k!. No floating point operations."""
from moments import *
from collections import Counter
from functools import lru_cache
def get(out,mode):
    A,W,N,B,D=build(4,words,mode=='freeze')
    d=len(words);K=8
    if mode in ('hopping','noV','noT','noN'):
        Q=A.tocoo();i,j=Q.row,Q.col
        if mode=='hopping':q=(i<d)&(j<d)
        if mode=='noV':q=N[i]==N[j]
        if mode=='noT':q=i%d==j%d
        if mode=='noN':q=i!=j
        A=Q.tocsr();Q.data[~q]=0;A=Q.tocsr()
    L=[d*sum(k<=z for k in D) for z in range(5)]
    X=[np.eye(d,dtype=np.int64)]
    for k in range(1,K+1):
        size=L[min(k,K-k)]
        op=A[:size,:len(X[-1])]
        assert int(abs(op).sum(axis=1).max())*int(abs(X[-1]).max())<2**63
        X.append(op@X[-1])
    # Balanced operator J=(A downs, B ups) represented by disjoint masks (A,B).
    code=sorted({(a&~b,b&~a)for a in words for b in words})
    pos={w:j for j,w in enumerate(words)}
    ix={t:[]for t in code}
    for i,a in enumerate(words):
        for j,b in enumerate(words):ix[a&~b,b&~a].append((i,j))
    M={t:np.zeros((d,K+1),dtype=np.int64)for t in code}
    for m in range(K+1):
        P=np.zeros((d,d,d),dtype=np.int64)
        bound=0
        for u in range(m+1):
            v=m-u
            # trace rho_ij = sum (H^u)_i (H^v)_j * (-1)^u i^(u+v) .
            l=min(len(X[u]),len(X[v]));a=X[u][:l].reshape(-1,d,d);b=X[v][:l].reshape(-1,d,d)
            norm=W[:l:d]
            cap=int(abs(a).max())*int(abs(b).max())*int(norm.max())*len(norm)
            assert cap<2**63
            val=np.einsum('kis,kjs,k->ijs',a,b,norm,optimize=True)
            bound+=int(abs(val).max())*comb(m,u)
            assert bound<2**63
            P+=val*((-1)**u*comb(m,u))
        assert np.array_equal(P,(-1)**m*P.transpose(1,0,2))
        for t in code:
            M[t][:,m]=sum((P[i,j] for i,j in ix[t]))
        assert (M[0,0][:,m]==int(m==0)).all()
    C={}
    def product(a,b):
        z=np.zeros_like(a)
        for j in range(2,K+1):
            for t in range(1,j):
                z[:,j]+=comb(j,t)*a[:,t]*b[:,j-t]
        return z
    for a,b in sorted(code[1:],key=lambda p:p[0].bit_count()):
        z=M[a,b].astype(object)
        assert not any(z[:,0])
        for i,j in C:
            if i&(a&-a) and i&a==i and j&b==j:
                z-=product(C[i,j],M[a^i,b^j].astype(object))
        C[a,b]=z
    def frac(q):
        return [str(F(int(v)*(-1)**(i//2),math.factorial(i)*14**i))for i,v in enumerate(q)]
    rows=[]
    for a,b in code:
        if a.bit_count()!=3 or a>b:continue
        for i,w in enumerate(words):
            row=[name(w),name(a),name(b)]
            for tab in [M,C]:
                v=tab[a,b][i,:]
                row+=[next((j for j,u in enumerate(v)if u),'')]+frac(v)
            rows.append(row)
    assert len(rows)==2450
    with open(out/(mode+'.csv'),'w')as f:
        w=csv.writer(f)
        w.writerow(['start','lower','raise']+sum(([z+'_first']+[z+str(j) for j in range(K+1)]for z in ('m','c')),[]));w.writerows(rows)
    print(mode,Counter(row[13]for row in rows),flush=True)
    print([r for r in rows if r[0]in ('246','357','136')and r[1:3]==['246','357']],flush=True)
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True)
    for m in ['full','freeze','noV','hopping','noT','noN']:get(out,m)
