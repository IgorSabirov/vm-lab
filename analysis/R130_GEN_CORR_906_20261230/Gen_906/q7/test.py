"""Numerical and independent assembly check of the nullspace and leading powers."""
import numpy as np,sys,csv,json,math
from pathlib import Path
import sympy as s
sys.path.insert(0,'inputs/Q7_Tick/src')
from evolution import build,words
dst=Path(sys.argv[1])
z=json.load(open(dst/'certificate.json')); odd=json.load(open(dst/'odd.json'))
def ar(q):return np.array(s.Matrix(q).evalf()).astype(complex)
M,T,U,O=[ar(q)for q in [z['order4'],z['order5'],z['order6'],odd['order7']]]
K=[M,T,U,O]
assert not T.any()
vals,V=np.linalg.eigh(M)
assert vals[0]>0
L=np.array([1j,1,-1-1j,1j,-1-1j])/np.sqrt(7); H=np.sqrt([1/7,1/7,2/7,1/7,2/7]);p=H**2
def rho(x):return np.outer(x,x.conj())
rs={'mixed':np.diag(p),'min':rho(L),'min*':rho(L.conj()),'max':rho(H),'357':np.diag([0,0,0,0,1])}
for i in range(5):rs['eig'+str(i+1)]=rho(V[:,i])
for a in [-1,1]:
 for b in [-1,1]:rs['triangle_%d_%d'%(a,b)]=rho(np.array([1j*a,1,-1-1j*b,1j*b,-1-1j*a])/np.sqrt(7))
def read(m,r):return np.trace(m@r).real
def write(fn,rows):
    with open(dst/fn,'w')as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
br=[]
for name,r in rs.items():
    br.append(dict(label=name,**{'c'+str(j+4):read(x,r)for j,x in enumerate(K)}))
write('powers.csv',br)
print('spectrum',vals,flush=True)
data=[];cv=[];en=[]
for R in [6,8,10]:
    A,B,v,d,(_,geo,load,fo,n)=build(R,2,True)
    del B
    ix=[i for i in range(35)if (load[i,0]**2).sum()<1e-14]
    assert [''.join(str(j+1)for j in range(7)if words[i]&(1<<j))for i in ix]==z['basis']
    N=np.tile(n,35)
    S=np.zeros((A.shape[0],5));S[np.array(ix)*d,np.arange(5)]=1
    P=[S]
    for j in range(1,6):P.append((A@P[-1])/j)
    diffs=[]
    for k in range(4,8):
        Nk=sum((1j)**(2*j-k)*(P[j].T@(N[:,None]*P[k-j])) for j in range(2,k-1))
        diffs.append(abs(Nk-K[k-4]).max())
    assert max(diffs)<1e-11
    del P
    print('R',R,A.shape,diffs,flush=True)
    def walk(X,t):
        y=X.copy();v=X.copy()
        for j in range(1,29):v=A@v*(-1j*t/j);y+=v
        assert np.linalg.norm(v)<1e-13
        return y
    for sign in [1,-1]:
        Y=S.astype(complex);last=0.
        for tau in [1/32,1/16,1/8,1/4,1/2,3/4,1]:
            t=sign*tau; Y=walk(Y,t-last);last=t
            norm=abs(Y.conj().T@Y-np.eye(5)).max()
            E=abs(Y.conj().T@(A@Y)).max()
            assert max(norm,E)<1e-10
            W=Y.conj().T@(N[:,None]*Y)
            a=[]
            VY=Y.reshape(35,d,5)
            for q,f in fo:
                l=np.flatnonzero(q<d)
                a.append(np.einsum('ski,skj,k->ij',VY[:,l,:].conj(),VY[:,q[l],:],f[l]))
            for name,r in rs.items():
                number=read(W,r);m=sum(abs(np.trace(aj@r))**2 for aj in a)
                data.append(dict(R=R,t=t,label=name,n=number,mean=m,fl=number-m,n_div_t4=number/t**4,odd_div_t7=(number-read(W,r.conj()))/(2*t**7),norm_error=norm,H_error=E))
            if sign==1:en.append((R,t,W))
            else:
                assert abs(W-en[-7+[1/32,1/16,1/8,1/4,1/2,3/4,1].index(tau)][2].conj()).max()<1e-11
        for _ in range(4):Y=walk(Y,-sign/4)
        echo=np.linalg.norm(Y-S)
        assert echo<1e-10
        cv.append(dict(R=R,sign=sign,dimension=A.shape[0],echo=echo,**{'error_c'+str(i+4):v for i,v in enumerate(diffs)}))
    write('check.csv',cv);write('two_time.csv',data)
    del A,Y,VY,S
# Full diagonal preparation family. All initial occupancies remain 3/7.
for R in [6,8]:
    A,B,v,d,(_,geo,load,fo,n)=build(R,2,True);del B
    N=np.tile(n,35)
    nr=[]
    for start in range(0,35,5):
        k=np.arange(start,start+5)
        S=np.zeros((A.shape[0],5),complex);S[k*d,np.arange(5)]=1
        Y=S.copy();last=0;vals=[]
        for t in [1/32,1/16,1/8,1/4,1/2]:
            Y=walk(Y,t-last);last=t;vals.append(N@(abs(Y)**2))
        nr.append(np.array(vals))
    nr=np.hstack(nr)
    for t,v in zip([1/32,1/16,1/8,1/4,1/2],nr):
        for s0 in [0,.25,.5,.75,1]:
            for sign in [1,-1]: # The diagonal ensemble is real, N(-t)=N(t).
                n0=(1-s0)*v.mean()+s0*(v[ix]@p)
                en0=dict(R=R,t=t*sign,s=s0,varF=6*(1-s0)/7,n=n0,n_div_t2=n0/t**2,n_div_t4=n0/t**4)
                if 'sweep' not in globals():sweep=[]
                sweep.append(en0)
    write('suppression.csv',sweep)
print('all checks passed')
