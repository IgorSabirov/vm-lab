"""Exact circuit checks for Compass_906. All arrays in the colour basis, only the final
numbers for the Haar mean converted to float for convenient display."""
import json,itertools,sys
from pathlib import Path
import sympy as s
from sympy import I, Matrix, eye, zeros, sqrt, kronecker_product as kron
sys.path.insert(0,str(Path(__file__).resolve().parent/'engine'))
import internal as u
if not __debug__:raise RuntimeError()
def cl(a): return a.applyfunc(s.expand)
def vec(a):return [list(map(str,row)) for row in a.tolist()]
def same(a,b):assert cl(a-b)==zeros(*a.shape),(a,b)
def ket(n,k):return eye(n)[:,k]
def X(d,m):return Matrix.hstack(*(ket(d,(k+m)%d) for k in range(d)))
def sign(p,j):return (-1)**((p&j).bit_count())
def phase(p,d):return s.diag(*[sign(p,j) for j in range(d)])
def channel(ops):
    assert len(ops)
    # Kraus matrices must send not just basis vectors but all coherences identically.
    for a in range(3):
        for b in range(3):
            ab=ket(3,a)*ket(3,b).T
            same(sum((k*ab*k.H for k in ops),zeros(3)),ab)
    return len(ops)
def roots():
    X2=Matrix([[0,1],[1,0]])
    S=Matrix([[0,1,0],[1,0,0],[0,0,1]]);T=s.diag(1,X2)
    V=X(3,1);same(S*T,V)
    res=[];a,b=(1+I)/2,(1-I)/2
    for h,k in itertools.product((1,-1),(I,-I)):
        R=cl((h*(eye(2)+X2)+k*(eye(2)-X2))/2)
        W=S*s.diag(1,R)
        same((S*W)**2,T);same(W.H*W,eye(3))
        Rj=(h+k)/2*eye(9)+(h-k)/2*kron(T,T)
        same(Rj**2,kron(T,T));same(Rj.H*Rj,eye(9))
        res.append({'symmetric':str(h),'antisymmetric':str(k),'W':vec(W)})
    # A unitary outside the exact root condition, same moduli
    om=(-1+I*sqrt(3))/2
    alt=om*Matrix([[a,b],[b,a]])
    same(alt.H*alt,eye(2));assert cl(alt**2)!=X2
    J=cl(a*kron(S,S)+b*kron(V,V))
    same(J.H*J,eye(9))
    ranks={}
    for l in ('joint','plus','minus'):
        M=zeros(9)
        for j,k in itertools.product(range(3),repeat=2):
            for m,(p,q) in u.site(u.r.mask(j+1,k+1),l,False):
                x,y=u.r.colors(m);M[3*(x-1)+y-1,3*j+k]+=(s.Integer(p)+I*q)/4
        exp=J if l=='joint' else kron(S*s.diag(1,(1 if l=='plus' else -1)*Matrix([[a,b],[b,a]])),S*s.diag(1,(1 if l=='plus' else -1)*Matrix([[a,b],[b,a]])))
        same(M,exp)
        ranks[l]=[M[:,j].reshape(3,3).rank() for j in range(9)]
    assert ranks['joint']==[1,1,1,1,2,2,1,2,2]
    assert ranks['plus']==ranks['minus']==[1]*9
    return {'roots':res,'ranks':ranks},J
def bell9():
    om=(-1+I*sqrt(3))/2
    def z(k):return cl(s.diag(*[om**((j*k)%3) for j in range(3)]))
    # Coefficient map for the input times the shared resource, scaled by sqrt(3).
    start=zeros(27,3)
    for j,k in itertools.product(range(3),repeat=2):start[9*j+3*k+k,j]=1
    right=zeros(27,3);wrong=zeros(27,3);basis=[]
    summary={}
    for m,n in itertools.product(range(3),repeat=2):
        bell=zeros(9,1)
        for j in range(3):bell[j*3+(j+m)%3]=om**((j*n)%3)
        basis.append(bell)
        right+=kron(bell,X(3,m)*z(-n));wrong+=kron(bell,X(3,m)*z(n))
    same(right,3*start);err=cl(wrong-3*start)
    assert err!=zeros(27,3)
    mat=Matrix.hstack(*basis);same(mat.H*mat,3*eye(9))
    for sig in (1,-1):
        ops=[];wrongphase=[]
        for m,n in itertools.product(range(3),repeat=2):
            # Literal contraction of subtractor then Fourier, branch by branch
            B=zeros(3)
            for j,k in itertools.product(range(3),repeat=2):
                if (k-j)%3==m:B[k,j]+=om**((sig*n*j)%3)/3
            same(B,X(3,m)*z(sig*n)/3)
            same(B.H*B,eye(3)/9)
            corr=cl(z(-sig*n)*X(3,-m)*B)
            same(corr,eye(3)/3);ops.append(corr)
            wrongphase.append(cl(z(sig*n)*X(3,-m)*B)==eye(3)/3)
        summary[str(sig)]={'corrected_branches':channel(ops),'wrong_sign_successes_as_channel':sum(wrongphase)}
        assert sum(wrongphase)==3
    return {'nonzero_entries_wrong_identity':sum(int(v!=0) for v in err),'branches_by_Fourier_sign':summary}
def frame12():
    # Using real vectors f indexed by (m,p).  f_jk = sign(p,j)[k=j+m]/2
    total=zeros(9);ops=[];witness=[]
    for m,p in itertools.product(range(3),range(4)):
        f=zeros(9,1)
        for j in range(3):f[3*j+(j+m)%3]=s.Rational(sign(p,j),2)
        total+=f*f.T
        k=f.reshape(3,3).T/sqrt(3)
        same(k.H*k,eye(3)/12)
        out=cl(phase(p,3)*X(3,-m)*k)
        same(out,eye(3)/(2*sqrt(3)));ops.append(out)
        witness.append([m,p,vec(2*f.reshape(3,3).T)])
    same(total,eye(9))
    return {'corrected_branches':channel(ops),'unnormalized_permutations':witness}
def dual(J):
    B=J[:,4].reshape(3,3).extract([0,2],[0,2])
    B=cl(B*s.diag(1,I));same(B,(1+I)/2*eye(2))
    C=cl(kron(B,B));same(C,I*eye(4)/2)
    V=eye(4)[:,:3]
    H=Matrix(4,4,lambda j,k:s.Rational(sign(int(j),int(k)),2))
    same(H.T*H,eye(4))
    perm=zeros(16)
    for j,k in itertools.product(range(4),repeat=2):perm[j*4+(k^j),4*j+k]=1
    meas=kron(H,eye(4))*perm
    same(meas.T*meas,eye(16))
    ops=[];raw=[]
    for m,p in itertools.product(range(4),repeat=2):
        b=meas[p*4+m,:].reshape(4,4)
        un=cl(C.T*b.T*V)
        Xm=Matrix.hstack(*(ket(4,j^m) for j in range(4)))
        same(un,I*Xm*phase(p,4)*V/4)
        same(un.H*un,eye(3)/16)
        corr=phase(p,4)*Xm*un
        same(corr,I*V/4)
        ops.append(V.T*corr);raw.append([m,p,vec(cl(un*(-4*I)))])
    # Projector onto the first 3 Schmidt labels, before the unknown input is touched.
    post=V.T*C*V; same(post,I*eye(3)/2)
    assert (post.H*post).trace()==s.Rational(3,4)
    return {'corrected_branches':channel(ops),'i_over_4_times':raw,'direct_rank3_preparation':'3/4'}
def retained():
    out={}
    for name,E in [('sign',Matrix([[0,0,0],[0,10,-I],[0,I,2]])/16),('joint',s.diag(0,2,1)/4)]:
        ev=list(E.eigenvals().keys())
        assert len(ev)==3
        fe=sum(sum(sqrt(k) for k in lst)**2 for lst in (ev,[1-k for k in ev]))/9
        out[name]={'effects_spectrum':list(map(str,ev)),'F_e':str(fe),'F_avg':str(((3*fe+1)/4).evalf(15))}
    return out
if __name__=='__main__':
    check,J=roots()
    results={'tiles':check,'standard':bell9(),'povm':frame12(),'dual':dual(J),'one_record':retained()}
    print(json.dumps(results,indent=2))

