"""Mass-normalized local spectral measure in the center-of-mass frame."""
from pathlib import Path
import argparse
import numpy as np
from scipy.linalg import eigh_tridiagonal
from fcc import assemble

def port_spectrum(n, h, m, count):
    ids, xyz, i, j, B, D = assemble(n,h)
    del i,j,B
    size=len(xyz)
    point=ids[0,0,0]
    masses=np.ones(size); masses[point]=m
    inv=1/np.sqrt(np.repeat(masses,3))
    # Reduce M^(-1/2) K M^(-1/2). Both in-plane directions have this measure
    # and all x/y cross terms vanish by the vertical mirror symmetries.
    dyn=D.multiply(inv[:,None]).multiply(inv[None,:]).tocsr()
    del D
    q=np.zeros((size,3)); q[point,1]=1/np.sqrt(m)
    q[:,1]-=np.sqrt(masses)/masses.sum()
    q=q.ravel()
    weight=q@q; q/=np.sqrt(weight)
    d=[]; e=[]; prev=np.zeros_like(q); last=0.
    for k in range(count):
        u=dyn@q-last*prev
        a=q@u; u-=a*q; d.append(a)
        if k==count-1: break
        last=np.linalg.norm(u)
        if last<1e-13: break
        e.append(last); prev,q=q,u/last
    lam,V=eigh_tridiagonal(d,e,lapack_driver=('stev' if len(d)<500 else 'stemr'))
    w=weight*V[0]**2
    assert abs(sum(w)-weight)<1e-11 and min(lam)>-1e-11
    return np.c_[np.maximum(lam,0),w]

def path(n,h,m,k):
    return Path('data')/f'spec_N{n}_H{h}_m{m:.6f}_K{k}.csv'

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('n',type=int); ap.add_argument('h',type=int)
    ap.add_argument('k',type=int); ap.add_argument('m',type=float,nargs='+')
    args=ap.parse_args()
    for m in args.m:
        a=port_spectrum(args.n,args.h,m,args.k)
        np.savetxt(path(args.n,args.h,m,args.k),a,delimiter=',',header='lambda,weight',comments='',fmt='%.16g')
