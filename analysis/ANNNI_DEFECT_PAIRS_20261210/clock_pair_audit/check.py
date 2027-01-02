"""Numerical audit of the three-state clock and periodic L=12 ANNNI ring."""
import csv
import json
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import eigh, expm
from scipy.sparse import coo_matrix

ROOT = Path(__file__).resolve().parent
KAPPA = 1.04


def clock():
    delta = 0.2
    H = np.array([[delta, 0, 1], [0, -delta, 1], [1, 1, 0]])
    e, V = np.linalg.eigh(H)
    omega = np.sqrt(2 + delta**2)
    phases = np.linspace(0.013, 7.3, 173)
    errors = []
    observability = []
    for t in phases:
        # e_b^T exp(-itH)
        row = (V[2] * np.exp(-1j*t*e)) @ V.T
        prob = abs(row[0] + row[1])**2 / 2, abs(row[0] - row[1])**2 / 2
        plus = 2*np.sin(omega*t)**2 / omega**2
        minus = 2*delta**2*(1-np.cos(omega*t))**2 / omega**4
        direct = expm(-1j*t*H)[2]
        probabilities = [abs(direct[0]+direct[1])**2/2, abs(direct[0]-direct[1])**2/2]
        errors.append([abs(prob[0]-plus),abs(prob[1]-minus),
                       abs(probabilities[0]-plus),abs(probabilities[1]-minus)])
        obs = np.outer(row.conj(), row)
        # Traceless Hermitian variations: two diagonals and three complex coherences.
        observability.append([obs[0,0].real-obs[2,2].real, obs[1,1].real-obs[2,2].real,
                              2*obs[1,0].real,-2*obs[1,0].imag,
                              2*obs[2,0].real,-2*obs[2,0].imag,
                              2*obs[2,1].real,-2*obs[2,1].imag])
    A = np.asarray(observability)
    null = np.array([[1,-1,0,0,0,0,0,0],[0,0,0,0,1,0,1,0],[0,0,0,0,0,1,0,-1]]).T
    # Normalize directions to unit Euclidean length in these coordinates.
    e_null = abs(A @ (null / np.sqrt(2))).max(axis=0)
    assert np.linalg.matrix_rank(A, tol=1e-10)==5 and max(e_null)<1e-12
    return dict(errors=np.max(errors,axis=0).tolist(),rank=5,kernel_residuals=e_null.tolist(),
                first_crossing=np.arccos(-1/(1+delta**2))/omega,period=2*np.pi/omega)


def wall_masks(x, L):
    def roll(v):
        return (v>>1)|((v&1)<<(L-1))
    n=x^roll(x)
    return ((1<<L)-1)^(n|roll(n)), n&roll(n)


def count_pairs():
    summary={}
    for L in (8,10,12,14,16,18,20):
        counts=Counter()
        for start in range(0,1<<L,1<<16):
            x=np.arange(start, min(start+(1<<16),1<<L),dtype=np.int64)
            a,b=wall_masks(x,L)
            valid=(np.bitwise_count(a)==1)&(np.bitwise_count(b)==1)
            for left,right in zip(a[valid].tolist(),b[valid].tolist()):
                counts[(left.bit_length()-right.bit_length())%L]+=1
        assert (not counts) if L%4 else all(counts[r]==2*L for r in range(2,L,2))
        summary[L]=dict(sorted(counts.items()))
    return summary


def bit_audit(L=12):
    keys=range(1<<L)
    bits=np.arange(1<<L)
    a,b=wall_masks(bits,L)
    n0,n1=np.bitwise_count(a).astype(int),np.bitwise_count(b).astype(int)
    pair=(n0==1)&(n1==1)
    four=(n0==4)&(n1==0)
    E=(2*KAPPA-1)*n0+(2*KAPPA+1)*n1
    # Cross-check the diagonal using the original spin Hamiltonian.
    def correlation(q):
        z=((bits<<q)&((1<<L)-1))|(bits>>(L-q))
        return L-2*np.bitwise_count(bits^z).astype(int)
    assert np.allclose(E, -correlation(1)+KAPPA*correlation(2)+KAPPA*L)
    rows=np.repeat(bits,L)
    cols=(bits[:,None] ^ (1<<np.arange(L))).ravel()
    X=coo_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(keys),)*2).tocsr()
    W=X[pair][:,pair].toarray()
    w,Z=eigh(W)
    Z=Z[:,abs(w)<1e-9]
    reached=np.asarray(X[:,pair].sum(axis=1)).ravel().astype(int)
    outside=(reached>0)&~pair
    B=X[outside][:,pair]@Z
    mu=np.linalg.eigvalsh(B.T @ (B/(4*KAPPA-E[outside])[:,None]))
    terms={}
    for a,b in sorted(set(zip(n0[outside].tolist(),n1[outside].tolist()))):
        use=outside&(n0==a)&(n1==b)
        terms[f'{a},{b}']=[int(reached[use].sum()),int(use.sum()),int(((n0==a)&(n1==b)).sum())]
    offset_degree = defaultdict(set)
    annihilation = Counter()
    vac = (n0==0)&(n1==0)
    for i,y in enumerate(bits[pair].tolist()):
        zero,one=wall_masks(y,L)
        r=(zero.bit_length()-one.bit_length())%L
        offset_degree[r].add(int(W[i].sum()))
        annihilation[r]+=int(vac[[y^(1<<b) for b in range(L)]].sum())
    assert all(len(v)==1 for v in offset_degree.values())
    facts=dict(degree_by_offset={r:next(iter(v)) for r,v in offset_degree.items()},
               annihilation_by_offset=dict(annihilation),pair=int(pair.sum()),four=int(four.sum()),W={str(v):c for v,c in sorted(Counter(w.round(9)).items())},
               within=int(W.sum()),outside=terms,h2_range=[float(mu[0]),float(mu[-1])])
    return E, X, pair, four, facts


def make_orbits(L):
    assigned=set()
    orbits=[]
    mask=(1<<L)-1
    for x in range(1<<L):
        if x in assigned:
            continue
        elem=[]
        for inv in (0,1):
            y=x^(mask*inv)
            for shift in range(L):
                elem.append((y,shift,inv))
                y=((y<<1)&mask)|(y>>(L-1))
        assigned.update(y for y,_,_ in elem)
        orbits.append(elem)
    return orbits


def block(orbits,L,m,eta,E,X,pair,four):
    rows=[]; cols=[]; weights=[]; reps=[]
    for orbit in orbits:
        phases=defaultdict(complex)
        for y,shift,inv in orbit:
            phases[y]+=np.exp(2j*np.pi*m*shift/L)*eta**inv
        norm=np.linalg.norm(list(phases.values()))
        if norm<1e-9:
            continue
        cols.extend([len(reps)]*len(phases))
        reps.append(orbit[0][0])
        rows.extend(phases)
        weights.extend(v/norm for v in phases.values())
    U=coo_matrix((weights,(rows,cols)),shape=(1<<L,len(reps))).tocsr()
    return E[reps],(U.conj().T@(X@U)).toarray(),pair[reps],four[reps]


def cluster(e,x,h):
    return eigh(np.diag(e)-h*x,subset_by_value=(4*KAPPA-.70,4*KAPPA+.75),driver='evr')


def track(e,x,nzero,steps):
    h0=.0001
    vals,V=cluster(e,x,h0)
    initial=np.argsort(abs(vals-4*KAPPA))[:nzero]
    basis=V[:,initial]
    quality=1.
    for h in np.linspace(h0,.05,steps+1)[1:]:
        vals,V=cluster(e,x,h)
        overlap=basis.conj().T@V
        chosen=np.argsort(np.sum(abs(overlap)**2,axis=0))[-nzero:]
        quality=min(quality,float(np.linalg.svd(overlap[:,chosen],compute_uv=False)[-1]**2))
        basis=V[:,chosen]
    return np.sort(vals[chosen]),quality


def scan():
    L=12
    E,X,pair,four,facts=bit_audit(L)
    orbits=make_orbits(L)
    subset=[]; bare=Counter(); actual=[]; checks=[]; overlaps=[]
    for m,eta in product(range(L),(-1,1)):
        e,x,p,f=block(orbits,L,m,eta,E,X,pair,four)
        w=np.linalg.eigvalsh(x[np.ix_(p,p)])
        nzero=int(sum(abs(w)<1e-9))
        if m%3==0:
            bare['pair']+=int(sum(p));bare['four']+=int(sum(f));bare['kernel']+=nzero
            vals,V=cluster(e,x,.05)
            for val,wp,wf in zip(vals,np.sum(abs(V[p])**2,axis=0),np.sum(abs(V[f])**2,axis=0)):
                subset.append((float(val),float(wp),float(wf),m,eta))
        a,qa=track(e,x,nzero,96)
        b,qb=track(e,x,nzero,192)
        vals,V=cluster(e,x,.05)
        for i,v in enumerate(b):
            j=np.argmin(abs(vals-v))
            actual.append((m,eta,i+1,float(v),float(v-4*KAPPA),
                           float(sum(abs(V[p,j])**2)),float(sum(abs(V[f,j])**2))))
        checks.append(max(abs(a-b)));overlaps.append(qb)
    assert len(actual)==40 and len(subset)==110 and max(checks)<1e-9
    subset.sort()
    for name,rows,header in [('window',subset,('energy','pair_weight','four00_weight','m','eta')),
                             ('kernel_branches',actual,('m','eta','index_at_final_h','energy','shift','pair_weight','four00_weight'))]:
        with (ROOT/(name+'.csv')).open('w',newline='') as f:
            out=csv.writer(f);out.writerow(header);out.writerows(rows)
    return dict(**facts,selected_at_h0=bare,edges=[subset[0],subset[-1]],
                most_mixed=min(subset,key=lambda v:abs(v[1]-v[2])),
                tracked_shift_range=[min(r[4] for r in actual),max(r[4] for r in actual)],
                worst_step_overlap=min(overlaps),track_grid_difference=max(checks))


if __name__=='__main__':
    result=dict(clock=clock(),offsets=count_pairs(),ring=scan())
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:result[k] for k in ('clock','ring')},indent=2))
