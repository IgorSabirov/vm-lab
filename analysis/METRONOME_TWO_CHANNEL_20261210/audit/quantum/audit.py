"""Correlations, partial transpose, block Bell, and registered entropy controls."""
import csv
import numpy as np
from scipy.linalg import eigvalsh
from state import ROOT, L, labels, z, load

def save(name, rows):
    with (ROOT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys()); writer.writeheader(); writer.writerows(rows)

def reduce(psi,sites):
    order=[L-1-j for j in sites]+[L-1-j for j in range(L) if j not in sites]
    M=psi.reshape([2]*L).transpose(order).reshape(1<<len(sites),-1)
    return M@M.conj().T

def entropy(rho):
    p=np.linalg.eigvalsh(rho); p=p[p>1e-15]
    return -np.dot(p,np.log2(p))

def concurrence(rho):
    Y=np.array([[0,-1j],[1j,0]])
    yy=np.kron(Y,Y)
    p,v=np.linalg.eigh(rho); root=(v*np.sqrt(np.maximum(0,p)))@v.conj().T
    H=root@yy@rho.conj()@yy@root
    s=np.sqrt(np.maximum(0,np.linalg.eigvalsh((H+H.conj().T)/2)))
    return max(0,2*s[-1]-sum(s))

def pair_check(psi):
    ptmin, cmax, n_ent = 1.,0.,0
    pairmax=None
    for i in range(L):
        for j in range(i+1,L):
            rho=reduce(psi,[i,j])
            pt=rho.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
            low=np.linalg.eigvalsh(pt)[0]
            c=concurrence(rho)
            assert (low<-1e-8) == (c>1e-8)
            if c>cmax: pairmax=(i,j)
            cmax=max(cmax,c); ptmin=min(ptmin,low); n_ent+=int(low<-1e-8)
    return ptmin,cmax,n_ent,str(pairmax)

def run():
    U,E,amp,mod,_,_=load()
    period=2*np.pi/(E[3]-E[0])
    def proj(f): return U.conj().T@(f[:,None]*U)
    ZZ=np.array([proj(z[:,0]*z[:,r]) for r in range(1,9)])
    bounds=[]
    for r,M in enumerate(ZZ,1):
        a,b=np.linalg.eigvalsh(M)[[0,-1]]
        floor=max(a,-b,0)
        bounds.append(dict(r=r,lo=a,hi=b,min_abs=floor,CHSH_lower=2*np.hypot(1,floor)))
    near_avg=np.linalg.eigvalsh(proj((z*np.roll(z,-1,axis=1)).mean(1)))
    print('bounds',bounds,'average NN',near_avg,flush=True)
    save('bounds.csv',bounds)
    save('mean_nearest_eigenvalues.csv',[{'eigenvalue':y} for y in near_avg])
    pair=mod.pair[mod.orbit]; d=mod.d[mod.orbit]
    ph=mod.phase[mod.orbit]*np.exp(2j*np.pi/L*mod.shift.astype(float))
    # Reproduce the supplement's bond-midpoint convention, including its
    # choice of the negative arc for an antipodal pair.
    walls=z!=np.roll(z,-1,axis=1); nxt=np.roll(walls,-1,axis=1)
    wall0=np.argmax(~(walls|nxt),axis=1); wall1=np.argmax(walls&nxt,axis=1)
    arc=(wall1-wall0+L//2)%L-L//2
    mid_phase=pair*np.exp(2j*np.pi*((wall0+arc//2)%L)/L)
    period4=np.array([1.,1.,-1.,-1.]*4)
    generators=[z@np.roll(period4,s)/2 for s in (0,1)]
    series=[]; pairs=[]; offsets=np.arange(L)
    for step,frac in enumerate(np.linspace(0,4,129)):
        w=np.exp(-1j*(E-E[0])*period*frac)*amp
        A=np.sqrt(2)*(U[:,:3]@w[:3]); B=np.sqrt(2)*(U[:,3:]@w[3:])
        psi=(A+B)/np.sqrt(2); prob=abs(psi)**2
        dist=(prob@d)/(prob@pair); center=(np.angle(prob@(ph*pair))*L/(2*np.pi))%L
        bond_center=(np.angle(prob@mid_phase)*L/(2*np.pi))%L
        sites=(int(np.round(bond_center))-1+np.arange(4))%L
        rho=reduce(psi,sites); mix=(reduce(A,sites)+reduce(B,sites))/2
        # Fixed partition A=0..7, B=8..15. Pick spins 7 and 9.
        c=prob@(z[:,7]*z[:,9])
        score2=2*np.hypot(1,c)
        # Also evaluate same observables translated with center. X strings are
        # measured locally on each party, with one full block product per side.
        shift=int(np.floor(center+.5))%L
        cmove=prob@(z[:,(7+shift)%L]*z[:,(9+shift)%L])
        # Opposite halves with adjacent edges near packet centroid as a separate readout.
        boundary=int(np.floor(center+.5))%L
        cnear=prob@(z[:,(boundary-1)%L]*z[:,(boundary+1)%L])
        fq=[4*(prob@(g*g)-(prob@g)**2) for g in generators]
        sm=entropy(mix); sc=entropy(rho)
        series.append(dict(t_T=frac,center=center,d=dist,S4=sc,S4mix=sm,delta_S=sc-sm,
                           ZZ_7_9=c,CHSH_blocks=score2,CHSH_translated=2*np.hypot(1,cmove),
                           CHSH_center_boundary=2*np.hypot(1,cnear),FQ_ppmm=fq[0],FQ_shift=fq[1]))
        if step%8==0:
            lo,cm,n,ij=pair_check(psi)
            pairs.append(dict(t_T=frac,min_PT=lo,Cmax=cm,n_ent=n,pair_at_Cmax=ij))
    save('time.csv',series);save('pairs.csv',pairs)
    print('pairs',pairs[:5],flush=True)
    for cut in [33,129]:
        ent=np.array([r['delta_S'] for r in series[:cut]])
        ds=[r['d'] for r in series[:cut]]
        print('entropy',cut,np.ptp(ent),np.corrcoef(ds,ent)[0,1])
    print('sample',series[0])
if __name__=='__main__': run()
