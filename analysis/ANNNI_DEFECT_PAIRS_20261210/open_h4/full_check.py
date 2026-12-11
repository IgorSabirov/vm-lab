"""Exact diagonalization, including the polar rotation into the original spin basis."""
import csv
import numpy as np
from scipy import sparse
from scipy.linalg import eigh, svd
from orders import OUT,levels,evaluate,energy,signature,q


def symmetry_blocks(L):
    N=1<<L;mask=N-1
    bits=np.arange(N)
    reverse=[int(f'{i:0{L}b}'[::-1],2) for i in range(N)]
    taken=set();orbits=[]
    for y in range(N):
        if y in taken: continue
        orb=(y,reverse[y],y^mask,reverse[y]^mask)
        orbits.append(orb);taken.update(orb)
    xx=(bits[:,None]^(1<<np.arange(L))).ravel()
    v=sparse.coo_matrix((-np.ones(N*L),(np.repeat(bits,L),xx)),shape=(N,N)).tocsr()
    for eta in (1,-1):
        for parity in (1,-1):
            rows=[];cols=[];vals=[];reps=[]
            for orb in orbits:
                phases={}
                for y,amp in zip(orb,(1,parity,eta,eta*parity)):
                    phases[y]=phases.get(y,0)+amp
                length=np.sqrt(sum(a*a for a in phases.values()))
                if length==0:continue
                cols.extend([len(reps)]*len(phases));reps.append(orb[0])
                rows.extend(phases);vals.extend(a/length for a in phases.values())
            U=sparse.coo_matrix((vals,(rows,cols)),shape=(N,len(reps))).tocsr()
            e=np.array([energy(y,L) for y in reps])
            yield U,e,(U.T@v@U).toarray()


def check(L):
    data=levels(L)
    outputs=[evaluate(L,E,P) for E,P in data]
    analytic=[v[0] for v in outputs]
    hs=(.006,.004,.002,.001)
    results={(i,h):np.zeros((len(P),len(P))) for i,(_,P) in enumerate(data) for h in hs}
    worst_overlap=1.
    for U,e,v in symmetry_blocks(L):
        for i,(E,P) in enumerate(data):
            in_level=np.where(e==E)[0]
            start=sum(e<E);end=start+len(in_level)-1
            if end<start: continue
            T=U[P][:,in_level]
            for h in hs:
                # Centering at the unperturbed energy protects small energy differences.
                w,Y=eigh(np.diag((e-E)/q)+h*v,subset_by_index=(start,end))
                s,sing,vt=svd(Y[in_level,:],full_matrices=False)
                worst_overlap=min(worst_overlap,min(sing))
                polar=s@vt
                K=(polar*w)@polar.T
                results[i,h]+=T@K@T.T
    assert worst_overlap>.88
    records=[]
    for i,(E,P) in enumerate(data):
        cut=sum(signature(y,L)[:2]==(1,1) for y in P)
        sign=np.array([(-1)**y.bit_count() for y in P])
        coeff=[M.toarray() for M in analytic[i]]
        for h in hs:
            K=results[i,h]; even=(K+sign[:,None]*K*sign[None,:])/2
            cross=even[:cut,cut:]/h**4
            err=np.linalg.norm(cross-coeff[3][:cut,cut:])
            pred=sum(h**j*M for j,M in enumerate(coeff,1))
            spec=np.linalg.eigvalsh(K)
            errors=[]
            for trunc in (2,3,4):
                errors.append(max(abs(spec-np.linalg.eigvalsh(sum(h**j*M for j,M in enumerate(coeff[:trunc],1))))))
            Z,k=outputs[i][-2:]
            ker_cross=Z[:cut,:k].T@cross@Z[cut:,k:]
            rich_whole=rich_kernel=None
            if 2*h in hs:
                coarser=results[i,2*h]
                coarse_even=(coarser+sign[:,None]*coarser*sign[None,:])/2
                rich=(4*cross-coarse_even[:cut,cut:]/(2*h)**4)/3
                rich_whole=np.linalg.norm(rich-coeff[3][:cut,cut:])
                rich_kernel=np.linalg.norm(Z[:cut,:k].T@rich@Z[cut:,k:])
            records.append((L,i,h,np.linalg.norm(cross),err,*errors,np.linalg.norm(ker_cross),rich_whole,rich_kernel))
    return records

if __name__=='__main__':
    rows=check(8)+check(12)
    with (OUT/'full_H.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['L','upper','h','ED_even_cross_frobenius_div_h4','cross_coefficient_error','spectrum_error_order2','spectrum_error_order3','spectrum_error_order4','ED_even_kernel_cross_frobenius_div_h4','Richardson_cross_error','Richardson_kernel_norm']);w.writerows(rows)
    for row in rows: print(*row)
