"""Exact global-spin-inversion and one-site translation blocks, with local readouts."""
from pathlib import Path
import csv
import numpy as np
from scipy import sparse
from scipy.linalg import eigh
from scipy.optimize import linear_sum_assignment
OUT=Path(__file__).resolve().parent
HFIELD=.05
KAPPA=1.04
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
ops=np.array([np.kron(a,b) for a in pauli for b in pauli])

def write(path,rows):
    with (OUT/path).open('w',newline='') as f:
        if rows:
            w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)

class Model:
    def __init__(self,L):
        self.L=L;states=np.arange(1<<L);mask=(1<<L)-1
        self.orbit=np.full(len(states),-1,dtype=int)
        self.shift=np.zeros(len(states),np.int8); self.flip=np.zeros_like(self.shift)
        reps=[]; sizes=[];stabs=[]
        for s in states:
            if self.orbit[s]>=0:continue
            j=len(reps);reps.append(s);sy=[];size=0
            for f in [0,1]:
                y=int(s)^(mask*f)
                for r in range(L):
                    if y==s:sy.append((r,f))
                    if self.orbit[y]<0:
                        self.orbit[y]=j;self.shift[y]=r;self.flip[y]=f;size+=1
                    y=((y<<1)&mask)|(y>>(L-1))
            sizes.append(size);stabs.append(sy)
        self.reps=np.array(reps); self.sizes=np.array(sizes); self.stabs=stabs
        adj=self.reps[:,None]^(1<<np.arange(L))
        self.rows=self.orbit[adj].ravel();self.cols=np.repeat(np.arange(len(reps)),L)
        self.jump=self.shift[adj].ravel();self.toggle=self.flip[adj].ravel()
        spin=1-2*((self.reps[:,None]>>np.arange(L))&1)
        n=spin!=np.roll(spin,-1,axis=1);nn=np.roll(n,-1,axis=1)
        s0=~(n|nn);s1=n&nn
        self.n0=s0.sum(1);self.n1=s1.sum(1)
        self.pair=(self.n0==1)&(self.n1==1)
        self.four=(self.n0==4)&(self.n1==0)
        d=abs(np.argmax(s0,axis=1)-np.argmax(s1,axis=1))
        self.d=np.minimum(d,L-d)*self.pair
        roots=np.exp(2j*np.pi*(np.arange(L)+1)/L)
        # First spatial Fourier component of all cores. For a pair the argument
        # is the midpoint of the shorter arc. For four it is the circular centroid.
        self.centroid=(s0|s1)@roots/np.maximum(1,self.n0+self.n1)
        self.centroid[abs(self.centroid)<1e-12]=0
        self.phase=np.exp(1j*np.angle(self.centroid))*(self.centroid!=0)
        self.diameter=np.zeros(len(reps),int)
        for i in np.flatnonzero(self.pair|self.four):
            sites=np.flatnonzero(s0[i]|s1[i])
            self.diameter[i]=L-np.max(np.diff(np.r_[sites,sites[0]+L]))
        self.near=self.pair&(self.d<=4)
        self.cluster=(self.pair|self.four)&(self.diameter<=4)

    def block(self,m,p):
        L=self.L;k=2*np.pi*m/L
        good=np.array([all(abs(np.exp(1j*k*r)*p**f-1)<1e-8 for r,f in ss) for ss in self.stabs])
        idx=np.cumsum(good)-1;i=self.cols;j=self.rows
        ok=good[i]&good[j]
        vals=-getattr(self,"h",HFIELD)*np.sqrt(self.sizes[i[ok]]/self.sizes[j[ok]])*np.exp(-1j*k*self.jump[ok])*p**self.toggle[ok]
        H=sparse.coo_matrix((vals,(idx[j[ok]],idx[i[ok]])),shape=(sum(good),sum(good))).tocsr()
        assert max(abs((H-H.getH()).data),default=0)<1.e-10
        return good,H

    def solve(self,m,p,kappa=KAPPA):
        good,H=self.block(m,p)
        e=((2*kappa-1)*self.n0+(2*kappa+1)*self.n1)[good]
        H=H+sparse.diags(e)
        if self.L>=16 and getattr(self,"invariant_solver",self.L>=20):
            active=np.abs(e-4*kappa)<.70
            A=H[active][:,active].toarray()
            B=H[~active][:,active].toarray()
            D=H[~active][:,~active].tocsr()
            diag=e[~active]
            # The remote subspace includes the vacuum and all higher sectors.
            # Recursively solve the invariant-graph equation, retaining them all.
            center=4*kappa
            off=D-sparse.diags(diag)
            Vq=np.zeros(B.shape,complex)
            for step in range(45):
                eff=A+B.conj().T@Vq
                R=B+off@Vq+(diag-center)[:,None]*Vq-Vq@(eff-center*np.eye(len(A)))
                if np.max(np.linalg.norm(R,axis=0))<2e-10:break
                Vq-=R/(diag-center)[:,None]
            else:raise RuntimeError('invariant subspace did not converge')
            U=np.zeros((len(e),len(A)),complex)
            U[active]=np.eye(len(A));U[~active]=Vq
            metric=U.conj().T@U
            hproj=metric@eff
            EE,vec=eigh((hproj+hproj.conj().T)/2,metric)
            W=U@vec
            assert np.max(np.linalg.norm(H@W-W*EE,axis=0))<1e-8
            keep=(EE>4*kappa-.70)&(EE<4*kappa+.75)
            V=np.zeros((len(self.reps),sum(keep)),complex);V[good]=W[:,keep]
            return EE[keep],V
        D=H.toarray()
        if np.max(abs(D.imag))<1e-12:D=D.real
        E,W=eigh(D,subset_by_value=(4*kappa-.70,4*kappa+.75),check_finite=False,driver='evr')
        assert np.max(np.linalg.norm(H@W-W*E,axis=0))<1e-9
        V=np.zeros((len(self.reps),len(E)),complex);V[good]=W
        return E,V

    def expand(self,m,p,v):
        return (v/np.sqrt(self.sizes))[self.orbit]*np.exp(2j*np.pi*m*self.shift.astype(float)/self.L)*p**self.flip

def bell(psi,L,i,j):
    v=np.moveaxis(psi.reshape((2,)*L),[L-1-i,L-1-j],[0,1]).reshape(4,-1)
    rho=v@v.conj().T
    T=np.einsum('aij,ji->a',ops,rho).real.reshape(3,3)
    s=np.linalg.svd(T,compute_uv=False)
    return 2*np.linalg.norm(s[:2])
