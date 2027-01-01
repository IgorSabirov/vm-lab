"""Both directions, no imposed phase. Solve kets then partial trace without time reversal substitution."""
from moments import *
import os
def ladders(Y):
    # At each epoch trace out all geometry and mode states.
    d=len(words);Z=Y.reshape(-1,d,Y.shape[1]).transpose(2,1,0)
    R=Z@Z.conj().transpose(0,2,1)
    m={};c={}
    for i,a in enumerate(words):
        for j,b in enumerate(words):
            key=a&~b,b&~a;m[key]=m.get(key,0)+R[:,i,j]
    assert abs(m[0,0]-1).max()<1e-10
    for a,b in sorted(m,key=lambda p:p[0].bit_count()):
        if not a:continue
        v=m[a,b].copy()
        for i,j in c:
            if i&(a&-a) and i&a==i and j&b==j:v-=c[i,j]*m[a^i,b^j]
        c[a,b]=v
    return {a:v for a,v in c.items() if a[0]<a[1] and a[0].bit_count()==3},m[2,4],m[42,84]
def evolve(A,x,t):
    y=x.copy();a=x.copy()
    for j in range(1,29):
        a=(A@a)*(-1j*t/(14*j));y+=a
    assert np.max(abs(a))<1e-14
    return y
def run(out,depth,all_inputs):
    A,W,N,B,D=build(depth,words)
    A=sp.diags(W**.5)@A@sp.diags(W**-.5)
    assert np.max(np.abs((A-A.T).data),initial=0.)<1e-13
    ref={(r['start'],r['lower'],r['raise']):float(F(r['c7']))for r in csv.DictReader(open(out/'full.csv'))}
    ids=list(range(35))if all_inputs else [words.index(i)for i in [19,37,42,73,84]]
    S=np.zeros((A.shape[0],len(ids)),complex)
    S[ids,range(len(ids))]=1
    detail=[];score=[];dictionary=[];prior={}
    for sign in [1,-1]:
        Y=S.copy();t=0
        for tau in [1/32,1/16,1/8,1/4,3/8,1/2,5/8,3/4,7/8,1,9/8,1.25]:
            v=sign*tau;Y=evolve(A,Y,v-t);t=v
            ks,current,raw=ladders(Y)
            n=N@(abs(Y)**2)
            ref0=np.array([[ref[name(words[i]),name(a),name(b)]for a,b in ks]for i in ids])
            G=np.stack(list(ks.values()),axis=1)
            if sign>0:prior[t]=G
            else:assert abs(G-prior[-t].conj()).max()<1e-11
            q=G.imag/tau**7
            err=abs(q-sign*ref0)
            for u,j in enumerate(ids):
                code=name(words[j])
                z=ks[42,84][u];det=abs(G[u].imag).max()
                detail.append([depth,code,t,n[u],current[u].imag,raw[u].imag,z.real,z.imag,z.imag/tau**7,det,err[u].max(),np.dot(q[u],ref0[u])])
                for (a,b),e in zip(ks,q[u]):dictionary.append([depth,code,t,name(a),name(b),e,ks[a,b][u].real/tau**7])
            # Compare with the exact short-time patterns. Orientation without knowing the original triple.
            unit=lambda X:X/np.linalg.norm(X,axis=1,keepdims=True)
            rho=unit(q)@unit(ref0).T
            same=(np.argmax(np.abs(rho),axis=1)==np.arange(len(ids)))
            right=(np.sign(rho[np.arange(len(ids)),np.argmax(np.abs(rho),axis=1)])==sign)
            score.append([depth,len(ids),v,len(ids),sum(right),sum(right&same),err.max(),np.min(np.linalg.norm(q,axis=1)),np.max(np.abs(n))])
        for j in range(10):Y=evolve(A,Y,-sign/8)
        assert np.max(abs(Y-S))<1e-11
        print('echo',depth,sign,np.max(abs(Y-S)),flush=True)
    for fil,header,rows in [('trajectory','depth input t N Im23 Im_raw246357 ReC ImC ImC_abs_t7 maxabsIm error_max dot',detail),('classify','depth n_input t n_total n_sign n_both max_error min_norm max_N',score),('spectrum','depth input t lower raise odd_div_abs_t7 real_div_abs_t7',dictionary)]:
        with open(out/f'{fil}{depth}.csv','w')as f:
            w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
if __name__=='__main__':
    import scipy.sparse as sp
    out=Path(sys.argv[1])
    for depth in (4,5,6):run(out,depth,depth<6)
