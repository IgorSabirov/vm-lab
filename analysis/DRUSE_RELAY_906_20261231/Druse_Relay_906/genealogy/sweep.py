from relay import *
def sweep(h):
    lib=ct.CDLL(str(D/'sweep.so'));f=lib.arrival
    f.argtypes=[ct.c_int]*5+[ct.c_void_p]*7+[ct.c_double]*2+[ct.c_void_p]*3
    f.restype=ct.c_int
    raw=np.loadtxt(I/f'paths{h}.csv.gz',delimiter=',',skiprows=1)
    out=[];witness=[]
    for first in (1710,1800):
        a,b=.002*first,12.494
        v=raw[raw[:,3]>a]
        lines=np.ascontiguousarray(v[:,0],dtype=np.int32);n=len(lines);L=int(lines.max())+1
        col=np.sort(v[:,4:].astype(np.int64),axis=1)
        A0=np.maximum(a,v[:,2]);A1=np.ascontiguousarray(v[:,3]);assert (A0<A1).all()
        s=np.zeros(L,np.int32);t=np.zeros_like(s)
        s[lines[(A0==a)&np.isin(col,G[:3]+512).any(1)]]=1
        t[lines[(A1==b)&np.isin(col,G[3:]+512).any(1)]]=1
        for k in (1,2,3,4):
            packed=np.stack([col[:,j]@(2048**np.arange(k)) for j in combinations(range(4),k)],axis=1)
            key=np.ascontiguousarray(np.unique(packed,return_inverse=True)[1].reshape(packed.shape),dtype=np.int32)
            for delay in [0.,.002,.12]:
                prior=None
                for order in [1,-1]:
                    left,right,init,goal=(A0,A1,s,t) if order==1 else (-A1,-A0,t,s)
                    cap=32;time=np.full((cap+1,L),1e9);prev=np.full((cap,L),-1,np.int32);num=np.zeros(cap,np.int32)
                    ptrs=[lines,key,left,right,init,goal,np.argsort(left).astype(np.int32)]
                    assert all(z.flags.c_contiguous for z in ptrs)
                    cnt=f(n,L,key.shape[1],int(key.max())+1,cap,*[z.ctypes.data for z in ptrs],left.min(),delay,time.ctypes.data,prev.ctypes.data,num.ctypes.data)
                    assert cnt!=-2
                    if order==-1:assert cnt==prior;continue
                    prior=cnt
                    p=dict(h=h,first=first,k=k,delay=delay)
                    out.append(dict(**p,changes=cnt,at_min=int(num[cnt]) if cnt>=0 else 0))
                    if cnt<0:continue
                    q=int(np.argmin(np.where(goal,time[cnt],np.inf)))
                    assert goal[q] and time[cnt,q]<b
                    r=[]
                    for m in range(cnt,0,-1):
                        z=prev[m-1,q];assert z>=0
                        tol=1e-11
                        tm=time[m,q]
                        assert tm>=time[m-1,z]+delay-tol
                        def support_at(y):
                            sel=(lines==y)&(A0<=tm)&(A1>tm)
                            assert int(sel.sum())==1
                            return set(col[sel][0].tolist()),float(A1[sel][0])
                        i1,j1=support_at(z);i2,j2=support_at(q)
                        assert len(i1&i2)>=k
                        r.append(dict(**p,step=m,infimum=tm,contact_until=min(j1,j2),old=z,new=q,common=' '.join(map(str,sorted(i1&i2)))))
                        q=z
                    assert init[q];witness+=r[::-1]
            print(h,first,k,[z['changes'] for z in out[-3:]],flush=True)
    return out,witness
if __name__=='__main__':
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','sweep.cpp','-o',str(D/'sweep.so')],check=True)
    for name,(a,b) in zip(['sweep','sweep_witness'],zip(sweep(8),sweep(9))):write(name,a+b)
