"""Local spectral response from the clean Bloch resolvent and a finite defect."""
import csv
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.signal import find_peaks
from model import DATA, T, CARRIER, COUPLING, make_lattice, mechanical

def neighborhood(n):
    mid=n//2
    return np.array([3*((y+mid)*n+x+mid)+o for y in (-1,0,1) for x in (-1,0,1) for o in range(3)])

def bloch_basis(n):
    kx,ky=np.meshgrid(2*np.pi*np.arange(n)/n,2*np.pi*np.arange(n)/n)
    kx=kx.ravel(); ky=ky.ravel()
    ex,ey=np.exp(1j*kx),np.exp(1j*ky)
    hk=np.zeros((n*n,3,3),complex)
    hk[:,1,0]=T*(ex-1)*(1+ey)
    hk[:,2,0]=T*(1+ex)*(1-ey)
    hk[:,0,1:]=hk[:,1:,0].conj()
    energy,u=np.linalg.eigh(hk)
    rows=[]
    for y in (-1,0,1):
        for x in (-1,0,1):
            factor=np.exp(1j*(kx*x+ky*y))/n
            for orb in range(3):
                rows.append((u[:,orb,:]*factor[:,None]).ravel())
    return energy.ravel(),np.array(rows)

def defect_t(g,variant):
    center=np.array([13,14])
    ring=[j for j in range(27) if j%3!=0 and j not in center]
    idx=center if variant=='bare' else np.r_[center,ring]
    inv=np.zeros((len(idx),len(idx)),complex)
    if variant!='bare':
        m=float(variant=='full')
        block=np.array([[.25,1j*m],[-1j*m,.25]])
        inv[2:,2:]=np.kron(np.eye(8),np.linalg.inv(block))
    return idx,np.linalg.inv(inv-g[np.ix_(idx,idx)])

def spectra():
    mask=np.ones(27,bool); mask[[13,14]]=False
    energies=np.arange(.06,.801,.002)
    summaries=[]
    for n in (21,41,81):
        levels,basis=bloch_basis(n)
        bt=basis.conj().T.copy()
        variants=['clean','bare','scalar','full']
        curves={v:[] for v in variants}
        for e in energies:
            g=(basis/(e+.026j-levels))@bt
            for v in variants:
                if v=='clean': gv=g
                else:
                    idx,tm=defect_t(g,v)
                    gv=g+g[:,idx]@tm@g[idx,:]
                curves[v].append(-np.imag(np.diag(gv)[mask].sum())/np.pi)
        a=np.column_stack([energies,*curves.values()])
        np.savetxt(DATA/f'spectrum_{n}.csv',a,delimiter=',',header='E,'+','.join(variants),comments='')
        # Peaks of full local DOS, not of full minus control, and no fit to STM energies.
        ix,prop=find_peaks(curves['full'],prominence=.5)
        for j in ix:
            summaries.append((n,energies[j],np.sqrt(CARRIER+COUPLING*energies[j]),curves['full'][j],curves['clean'][j]))
        print('peaks',n, np.round(energies[ix],3),flush=True)
    np.savetxt(DATA/'peaks.csv',summaries,delimiter=',',header='size,E,omega,full_LDOS,clean_LDOS',comments='')
    return sorted([row for row in summaries if row[0]==41],key=lambda row:row[3],reverse=True)[:2]

def map_at(n,e):
    h,xyz,_=make_lattice(n,'clean')
    sel=neighborhood(n)
    rhs=np.zeros((h.shape[0],len(sel)))
    rhs[sel,np.arange(len(sel))]=1.
    z=e+.026j
    lu=splu((z*sparse.eye(h.shape[0])-h).tocsc())
    col=lu.solve(rhs)
    g=col[sel]
    base=np.array([g[o,o] for o in range(3)])[xyz[:,2]]
    idx,t=defect_t(g,'full')
    # The unperturbed real H is symmetric, so the second resolvent factor is transposed.
    gv=base+np.sum((col[:,idx]@t)*col[:,idx],axis=1)
    np.savez_compressed(DATA/f'map_{e:.3f}.npz',xyz=xyz,clean=-base.imag/np.pi,full=-gv.imag/np.pi)
    hd,c,keep=make_lattice(n,'full')
    j=np.where(keep==sel[4])[0][0]
    source=np.zeros(len(keep)); source[j]=1
    direct=splu((z*sparse.eye(len(keep))-hd).tocsc()).solve(source)[j]
    assert abs(gv[sel[4]]-direct)<1e-10
    del lu
    for v in ('clean','bare','scalar','full'):
        hh,_,_=make_lattice(7,v)
        K=mechanical(hh)
        assert np.min(2*K.diagonal()-np.asarray(abs(K).sum(axis=1)).ravel())>.36
        assert np.max(abs(K-K.T).data,initial=0)==0

def check_compact():
    from scipy.linalg import eigh, svd
    out=[]
    for n in (11,17,21):
        for variant in ('clean','bare','scalar','full'):
            h,c,_=make_lattice(n,variant)
            # Purely geometrical search: all orbitals in the 3x3 patch, all phases free.
            core=np.flatnonzero(np.max(abs(c[:,:2]),axis=1)<=1)
            sub=h[core][:,core].toarray()
            e,vec=eigh(sub)
            outer=h[:,core].toarray()
            outer[core,:]=0
            for val in np.unique(np.round(e,9)):
                if not .01<val<1.58: continue
                basis=vec[:,abs(e-val)<1e-8]
                _,s,vh=svd(outer@basis,full_matrices=False)
                mask=s<1e-10
                if not mask.any():continue
                modes=basis@vh.conj().T[:,mask]
                res=np.linalg.norm(h[:,core]@modes-sparse.eye(h.shape[0],format='csr')[:,core]@(val*modes),axis=0)
                out.append((n,variant,val,len(res),res.max()))
                if n==17: np.savez_compressed(DATA/f'compact_{variant}_{val:g}.npz',xyz=c[core],basis=modes,singular_values=s)
            if variant=='scalar': assert any(r[:4]==(n,variant,.25,2) for r in out)
    d=np.load(DATA/'compact_scalar_0.25.npz')
    overlap=np.sum(abs(d['basis'])**2,axis=1)
    np.savetxt(DATA/'single_kick_projection.csv',np.column_stack((d['xyz'],overlap)),
               delimiter=',',header='cell_x,cell_y,orb,compact_energy_fraction',comments='')
    assert abs(overlap[np.all(d['xyz']==[1,0,1],axis=1)][0]-1/6)<1e-12
    with (DATA/'compact.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['size','variant','E','multiplicity','max_residual']);w.writerows(out)

if __name__=='__main__':
    check_compact()
    for row in spectra(): map_at(41,row[1])
