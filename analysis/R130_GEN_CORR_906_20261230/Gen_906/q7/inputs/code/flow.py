from qmodel import *
from time import perf_counter
from threadpoolctl import threadpool_limits
st=perf_counter()
names=['135','357','+','-','+i','-i']
def parts(Y):
    a,b=Y.T
    return [a,b]+[(a+u*b)/np.sqrt(2) for u in [1,-1,1j,-1j]]
def main():
    h=float(sys.argv[5]); n=int(sys.argv[6]);prefix=sys.argv[7]
    st0=np.zeros_like(V.T,dtype=complex)
    st0[words.index(21)*d,0]=1
    st0[words.index(84)*d,1]=1
    Y=st0
    v0=[6.5,6.5,5.875,5.875,0,0]
    fp=open(DEST/f'{prefix}{R}.csv','w')
    tab=None
    for k in range(n+1):
        if k:Y=step(Y,h)
        if len(sys.argv)>8 and k in (1,2,4,8,12,14,16,17,18,19,20,21,22,24):
            np.save(Path(sys.argv[8])/f'v{R}_{k}.npy',Y)
        a1=np.ascontiguousarray(Y)
        AY=A@a1
        # energy variance and norm for all six from a two-dimensional sector
        g=(AY.conj().T@AY); e2=a1.conj().T@AY; val=[]
        for i,(name,x) in enumerate(zip(names,parts(Y))):
            F,a,z,p=vec(x)
            Z=z.sum(); M=F@a; C=Z-M
            e=[np.array([1,0]),np.array([0,1])][i] if i<2 else np.array([1,[1,-1,1j,-1j][i-2]])/np.sqrt(2)
            n0=p.sum();N=layer@p
            E=(e.conj()@e2@e).real+4*n0
            var=(e.conj()@g@e).real-(E-4*n0)**2
            if k==0:v0[i]=var
            assert abs(var-v0[i])<1.e-9 and abs(n0-1)<1e-9,(k,var,v0[i],n0)
            q=dict(R=R,label=name,t=k*h,norm=n0,H=E,varH=var,n=N,nfl=N-np.vdot(a,a).real,J=-2*Z.imag,Jfl=-2*C.imag,Jmean=-2*M.imag,ReC=C.real,ImC=C.imag,alpha_im=np.linalg.norm(a.imag),Lint=2*Z.real,Hring=E-N-2*Z.real)
            for j in range(3):q.update({f'F{j}':F[j],f'a{j}_re':a[j].real,f'a{j}_im':a[j].imag})
            if tab is None: tab=csv.DictWriter(fp,fieldnames=list(q));tab.writeheader()
            tab.writerow(q)
            if i<2:val.append(' '.join(f'{v:.5f}'for v in [N,q['J'],q['Jfl']]))
        fp.flush();print(k,h*k,*val,round(perf_counter()-st,2),flush=True)
    fp.close()
if __name__=='__main__':main()
