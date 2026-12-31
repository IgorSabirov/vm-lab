from pathlib import Path
import os,numpy as np,ctypes as ct,hashlib,csv,subprocess
from scipy.spatial.distance import cdist
from scipy.spatial import cKDTree
D=Path(os.environ['LINEAGE_TMP']).resolve()
I,O=Path('inputs'),Path('out')
A,B,L=1800,7800,.002
data=np.load(I/'neighborhood.npz')
G=np.int32(data['centers']-512)
def build():
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-ffp-contract=off','-fno-math-errno','-shared','-fPIC','signal.cpp','-o',str(D/'signal.so')],check=True)
def lib():
    a=ct.CDLL(str(D/'signal.so'))
    i,v=ct.c_int,ct.c_void_p
    a.centro.argtypes=[i,v,v,v,v];a.centro.restype=None
    a.network.argtypes=[i,i,v,v,v];a.network.restype=i
    return a
def order(u):
    shape=u.shape[:-2]
    u=np.ascontiguousarray(u,dtype='d');assert u.shape[-2:]==(12,3)
    c=np.empty(shape);g=np.empty(shape);mates=np.empty(shape+(12,),np.int32)
    lib().centro(c.size,u.ctypes.data,c.ctypes.data,mates.ctypes.data,g.ctypes.data)
    return c,mates,g
def positive():
    def ring(n,angle,r,z):
        t=np.arange(n)*np.pi*2/n+angle
        return np.column_stack([r*np.cos(t),r*np.sin(t),z*np.ones(n)])
    side=lambda phi,z:ring(3,np.pi/6+phi,1/np.sqrt(3),z*np.sqrt(2/3))
    a=np.stack([np.vstack((ring(6,0,1,0),side(0,1),side(f,-1))) for f in [0,np.pi/3]])
    c=order(a)[0];assert np.allclose(c,[1,0],atol=1e-12)
    return c.tolist()
def get(h):
    X=np.load(D/f'H{h}.npy',mmap_mode='r')
    expected=dict(s.split() for s in (I/'dense_hashes.txt').read_text().splitlines())[str(h)]
    assert hashlib.sha256(memoryview(X)).hexdigest()==expected
    nbr=data[f'neighbors{h}']-512
    for j in [0,A,A+1,6247,B,12000]:
        assert np.array_equal(cKDTree(X[j]).query(X[j,G],k=13)[1][:,1:],nbr[j])
    return X,nbr,data[f'packing{h}']
def write(name,rows):
    with (O/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def support(n):
    return np.unique(np.append(n[:3],G[:3])),np.unique(np.append(n[3:],G[3:]))
def graph(h):
    X,nbr,classes=get(h)
    Y=X[A:B+1]
    r=np.zeros((len(Y),9),np.int32)
    assert lib().network(Y.shape[1],len(Y),Y.ctypes.data,G.ctypes.data,r.ctypes.data)==0
    ah,bh=support(nbr[A]); af,bf=support(nbr[B])
    amax,bmax=support(nbr[A:B+1].transpose(1,0,2))
    mind=[]
    for k,x in enumerate(Y):
        a,b=support(nbr[A+k])
        mind.append([cdist(x[G[:3]],x[G[3:]]).min(),cdist(x[a],x[b]).min(),cdist(x[ah],x[bf]).min(),cdist(x[amax],x[bmax]).min(),cdist(x[G[:3]],x[a[~np.isin(a,G)]]).min()])
    mind=np.array(mind)
    jumps=np.linalg.norm(np.diff(Y[:,G],axis=0),axis=2).max()
    jumps_all=np.linalg.norm(np.diff(Y[:,np.union1d(amax,bmax)],axis=0),axis=2).max()
    rows=[]
    for j,label in enumerate(('centers','moving','initial_to_end','ever','neighbor_check')):
        rows.append(dict(h=h,what=label,min=mind[:,j].min(),at=A+mind[:,j].argmin(),below23=(mind[:,j]<2.30).sum(),maxjump=jumps if not j else jumps_all,lower=mind[:,j].min()-(jumps if not j else jumps_all),shared=len(np.intersect1d(amax,bmax))))
    print('distances',rows,flush=True)
    Z=np.arange(len(X))
    C,_,gap=order(X[Z[:,None,None],nbr]-X[:,G,None,:])
    Cb,_,_=order(X[:,nbr[B]]-X[:,G,None,:])
    np.savez_compressed(O/f'observed{h}.npz',hops=r,distances=mind,C=C,Cb=Cb,gap=gap)
    hops=[];time=[];check=[]
    for j in range(6):
        val,cnt=np.unique(r[:,j],return_counts=True)
        for v,n in zip(val,cnt):
            hops.append(dict(h=h,cut=2.3 if j<3 else 1.35,center=G[3+j%3]+512,hops=v,count=n,first_graph=r[0,j],first_drift_force=r[-1,6+j] if j<3 else ''))
    for z in [0,1]:
        ix=slice(z*3,z*3+3)
        for kind in [0,1,2]:
            mask=classes[:,ix]==kind;d=C[:,ix][mask]
            check.append(dict(h=h,site=z,kind=kind,n=len(d),low=d.min(),median=np.median(d),high=d.max(),n_above=(d>=.5).sum()))
        for obs,name in [(C,'current'),(Cb,'fixed')]:
            d=obs[:,ix].mean(1)
            for u in [.4,.5,.6]:
                cross=np.where((d[:-1]>=u)!=(d[1:]>=u))[0]+1
                time.append(dict(h=h,site=z,mode=name,threshold=u,n=len(cross),first=cross[0] if len(cross) else '',last=cross[-1] if len(cross) else '',**{f'i{i}':d[i] for i in (0,1710,A,2405,3926,6247,B,12000)}))
    print('hops',hops,flush=True)
    return rows,hops,time,check
if __name__=='__main__':
    build();print(positive(),flush=True)
    for name,(a,b) in zip(['range','hops','timeline','classes'],zip(graph(8),graph(9))):write(name,a+b)
