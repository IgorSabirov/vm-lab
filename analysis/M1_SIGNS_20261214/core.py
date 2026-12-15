"""Phase-sensitive readout of the seven M1 outputs. Rows are x,p,x,p,... in the supplied file."""
import numpy as np, pandas as pd
import itertools as it
from functools import lru_cache
from pathlib import Path
import sys
from scipy.special import roots_hermitenorm
out=Path('results');out.mkdir(exist_ok=True)
main=np.load('input/all7.npz')
extra=np.load('input/extra128.npz')
omega=main['omega']
targets=main['targets']
pairs=['135/246','156/237']
us=np.array([[1,-1,1,-1,1,-1,0],[1,-1,-1,0,1,1,-1]])
times=sorted([k for k in main.files if k not in ['omega','targets'] and 'K' not in k and '_' not in k],key=float)
assert len(times)==30
new=['358.0','362.0']
allkeys=times+new
masks=np.arange(128)
bits=((masks[:,None]>>np.arange(7))&1)
sites=[''.join(str(a+1) for a in np.where(b)[0]) or '-' for b in bits]
sets=[np.flatnonzero(b) for b in bits]
sizes=bits.sum(1)
indices=np.nonzero((sizes%2==0)&(sizes>0))[0]
W=1-2*((bits@bits.T)%2)
assert np.array_equal(W@W,128*np.eye(128))
def save(rows,name):
    pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False,float_format='%.17g')
def ismain(k):return k in times
def isprimary(pi,k):return float(k)==targets[pi]
def matrices(d,k,T=0.):
    L=d[k][::2,:]
    Y=d[k+'K'+str(T)][::2,::2]
    C=(L[:,::2]-1j*L[:,1::2])/np.sqrt(2)
    V=.5*L@L.T+Y
    sd=np.sqrt(np.diag(V))
    return C/sd[:,None],(V+V.T)*.5/np.outer(sd,sd),sd
def at(k,T=0.):return matrices(main if ismain(k) else extra,k,T)
def mask_of(u):return int((1<<np.arange(7))@abs(u))
def off(t):
    f=np.zeros((2,128,2))
    f[:,0,0]=1.
    for j,u in enumerate(us):
        f[j,mask_of(u),1]=-2*(2/np.pi)**3*np.sin(float(t)*(omega@u))
    return f
@lru_cache(None)
def nodes(m,n):
    a,w=roots_hermitenorm(n)
    g=np.indices((n,)*m).reshape(m,-1)
    x=a[g].T.copy()
    weights=(w[g]/np.sqrt(2*np.pi)/a[g]).prod(axis=0)
    # Global reversal symmetry of integrand for even m. Retain just x_1>0.
    return x[len(x)//2:],weights[len(x)//2:]*2
def gh(C,R,n):
    m=len(C)
    x,w=nodes(m,n)
    r=x@C
    q=w*np.exp(-.5*np.einsum('ij,ij->i',x@(R-np.eye(m)),x))
    out1=np.empty((2,2))
    f=1-abs(r)**2
    for j,u in enumerate(us):
        a,b=np.flatnonzero(u>0),np.flatnonzero(u<0)
        z=r[:,a[0]].conj()*r[:,a[1]].conj()*r[:,a[2]].conj()*r[:,b[0]]*r[:,b[1]]*r[:,b[2]]
        p=.5*(f[:,a[0]]*f[:,a[1]]*f[:,a[2]]+f[:,b[0]]*f[:,b[1]]*f[:,b[2]])
        out1[j]=[q@p,2*(q@z.imag)]
    return (-2/np.pi)**(m//2)*out1
def gauss(C,R,n):
    coeff=np.zeros((2,128,2));coeff[:,0,0]=1.
    for h in indices:
        s=sets[h]
        coeff[:,h,:]=gh(C[s],R[np.ix_(s,s)],n)
    return coeff
def run():
    store={};checks=[]
    for k in allkeys:
        C,R,_=at(k)
        vals={}
        for n in [4,6,8]:
            v=gauss(C,R,n)
            vals[n]=v;store[k+'_'+str(n)]=v
        e=np.max(abs(vals[8]-vals[6]),axis=1)
        print(k, 'D8-D6',e[:,1],'mean',e[:,0],flush=True)
        for j,pair in enumerate(pairs):
            for m in [2,4,6]:
                ids=(sizes==m)
                d46=abs(vals[4][j,ids]-vals[6][j,ids]).max(axis=0)
                d68=abs(vals[8][j,ids]-vals[6][j,ids]).max(axis=0)
                checks.append(dict(t=k,pair=pair,m=m,mean46=d46[0],D46=d46[1],mean68=d68[0],D68=d68[1]))
        save(checks,'gh_check')
    np.savez(out/'gh.npz',**store)
if __name__=='__main__':run()
