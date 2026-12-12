"""Log-parameter variations around the distributed load (lambda,L)=(.3,.6)."""
from pathlib import Path
import sys,numpy as np,pandas as pd
o,out=map(Path,sys.argv[1:])
def read(p,k):return np.loadtxt(o/(p+'.'+k),delimiter=',',skiprows=1)
rows=[]
for N in [1024,2048,4096]:
 a=read(f'shot_{N}_A','signal')
 t=read(f'shot_{N}_A','ticks')[1::2,1]
 # Signed integral at the first tick frequency, causal [0,t6(A)] saved reference.
 ix=a[:,0]<=t[5]
 z=np.cos(2*np.pi*a[ix,0]/t[0])
 norm=np.max(abs(a[:,5]))*sum(ix)
 def Y(name):
    b=read(name,'signal')
    ts=read(name,'ticks')[1::2,1]
    return np.r_[np.dot((b[ix,5]-a[ix,5]),z)/norm,(ts-t)/t[0]]
 for ep in [.01,.02]:
    H=np.array([(Y(f'extra_{N}_p{k}_1_{ep}')-Y(f'extra_{N}_p{k}_-1_{ep}'))/(2*ep) for k in range(2)]).T
    for label,ii in [('wave,tick6',[0,6]),('tick4,tick6',[4,6])]:
        J=H[ii]
        sv=np.linalg.svd(J/np.linalg.norm(J,axis=1)[:,None],compute_uv=False)
        rows.append([N,ep,label,*J.flatten(),np.linalg.det(J),*sv,sv[1]/sv[0]])
df=pd.DataFrame(rows,columns='N eps observations d1_lam d1_L d2_lam d2_L det s1norm s2norm ratio_norm'.split())
df.to_csv(out/'sensitivity.csv',index=False)
print(df.to_string(index=False))
