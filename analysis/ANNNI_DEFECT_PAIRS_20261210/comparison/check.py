"""Verify ANNNI sector weights in bit space. Run with Python 3, NumPy >= 2, SciPy."""
import csv
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

HERE = Path(__file__).resolve().parent
KAPPA = 1.04


def window_masks(x, L, boundary):
    mask = (1 << L) - 1
    def right(y):
        return (y >> 1) | ((y & 1) << (L - 1))
    walls = x ^ right(x)
    if boundary == 'antiperiodic':
        walls ^= 1 << (L - 1)
    next_walls = right(walls)
    selected = (1 << (L - 2)) - 1 if boundary == 'open' else mask
    return selected & ~(walls | next_walls), selected & walls & next_walls


def target_graph(L, boundary, target):
    states = []
    for offset in range(0,1 << L,1 << 17):
        x = np.arange(offset,min(offset+(1<<17),1<<L),dtype=np.int64)
        a,b = window_masks(x,L,boundary)
        states.extend(x[(np.bitwise_count(a)==target[0]) & (np.bitwise_count(b)==target[1])].tolist())
    where = {v:i for i,v in enumerate(states)}
    neighbors = defaultdict(list)
    W = np.zeros((len(states),len(states)))
    for i,x in enumerate(states):
        for j in range(L):
            y = x^(1<<j)
            if y in where:
                W[i,where[y]] = 1
            else:
                neighbors[y].append(i)
    edge_rows=[]; edge_cols=[]; weight=[]
    for row,(y,cols) in enumerate(neighbors.items()):
        a,b=window_masks(y,L,boundary)
        weight.append(1 / ((2*KAPPA-1)*(target[0]-a.bit_count())+(2*KAPPA+1)*(target[1]-b.bit_count())))
        edge_rows.extend([row]*len(cols))
        edge_cols.extend(cols)
    B=coo_matrix((np.ones(len(edge_rows)),(edge_rows,edge_cols)),shape=(len(weight),len(states))).tocsr()
    D=B.T @ B.multiply(np.asarray(weight)[:,None])
    return states,W,D


def periodic_sectors(L):
    states,W,D=target_graph(L,'periodic',(1,1))
    labs=[]
    for y in states:
        a,b=window_masks(y,L,'periodic')
        x=b.bit_length()-1
        r=(a.bit_length()-1-x)%L
        labs.append((x,r,(y>>x)&1))
    x,r,inv=np.array(labs).T
    rows=[]
    for m in range(L):
        k=2*np.pi*m/L
        for eta in (-1,1):
            U=np.zeros((len(x),L//2-1),complex)
            U[np.arange(len(x)),r//2-1]=np.exp(-1j*k*x)*eta**inv / np.sqrt(2*L)
            block=U.conj().T @ W @ U
            vals,Z=np.linalg.eigh(block)
            V=U@Z[:,abs(vals)<1e-9]
            # Attachment uses the conjugate hopping in this Fourier basis.
            wrong=U@Z[:,abs(vals)<1e-9].conj()
            E=np.linalg.eigvalsh(V.conj().T@(D@V))
            F=np.linalg.eigvalsh(wrong.conj().T@(D@wrong))
            res=np.linalg.norm(W@V,ord=2)
            badres=np.linalg.norm(W@wrong,ord=2)
            rows.extend((L,m,eta,i+1,a,b,res,badres) for i,(a,b) in enumerate(zip(E,F)))
    w,Z=np.linalg.eigh(W)
    ker=Z[:,abs(w)<1e-9]
    ev=np.linalg.eigvalsh(ker.T@(D@ker))
    assert np.max(abs(np.sort([r[4] for r in rows])-ev))<1e-10
    return rows


def finite_size_state():
    L=8
    coeff=np.zeros(1<<L,dtype=int)
    for x in range(1<<L):
        a,b=window_masks(x,L,'periodic')
        if a.bit_count()==b.bit_count()==1:
            r=(a.bit_length()-b.bit_length())%L
            coeff[x]=int(r==2)-int(r==6)
    bits=np.arange(len(coeff))
    after=sum(coeff[bits^(1<<b)] for b in range(L))
    print('L=8 integer eigenstate: norm squared',coeff@coeff,'max|X v|',max(abs(after)))
    assert not after.any()


def boundaries():
    for L in (8,12,16,20):
        for mode,target in [('open',(1,1)),('antiperiodic',(2,0))]:
            states,W,D=target_graph(L,mode,target)
            w,Z=np.linalg.eigh(W)
            V=Z[:,abs(w)<1e-9]
            mu=np.linalg.eigvalsh(V.T@(D@V))
            print(L,mode,len(states),len(mu),round(w[-1],8),round(mu[0],8),round(mu[-1],8))
            if mode=='open':
                q=np.arange(1,L//2)
                single=2*np.cos(2*np.pi*q/L)
                predicted=np.repeat([a+b for i,a in enumerate(single) for b in single[i+1:]],8)
                assert np.max(abs(np.sort(predicted)-w))<1e-10
                edges=Counter(((y^(y>>1))&1)+(((y^(y>>1))>>(L-2))&1) for y in states)
                print('open boundary-wall counts',dict(edges))


if __name__=='__main__':
    finite_size_state()
    rows=sum((periodic_sectors(L) for L in (8,12,20,24)),[])
    with (HERE/'phase_check.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(('L','m','eta','index','mu_bit_space','mu_mismatched_phase','residual_fixed','residual_mismatched'))
        w.writerows(rows)
    boundaries()
