"""Exploratory search for a parallel shifted layer after seeing D5 with a failed angle."""
from finite import *
from grains import _polar
from scipy.sparse.csgraph import connected_components
def fit(x,q):
    y=x[q['b']];a=q['xb']-q['xb'].mean(0);b=y-y.mean(0)
    U=_polar(b.T@a);R=U@q['R0'];d=(q['xb'].mean(0)-y.mean(0)@U)@q['R0']+q['d0']
    return R,d
def angle(c):
    return np.degrees(np.arccos(np.clip(np.abs(c),0.,1.)))
def measure(x,q):
    k,_,tr,N,e,ids,n=look(x)
    R,d=fit(x,q);p=x@R+d
    return ids,n@R,p,k
def row(h,tag,i,x,q,src,ref):
    ids,n,p,k=measure(x,q);Z=q['N']
    u=ids[np.isin(ids,src)];a=n[np.isin(ids,src)]
    errors=angle(n@Z.T)
    rr=[]
    for j in range(4):
        height=p[src]@Z[j];d=height.mean()
        good=((errors[:,j]<=12)&(abs(p[ids]@Z[j]-d)<=.55))
        if good.any():
            marks=ids[good];mat=cdist(x[marks],x[marks])<=1.35
            _,lab=connected_components(mat,directed=False)
            hits=np.isin(marks,src);sizes=np.bincount(lab)
            selected=np.flatnonzero(np.isin(lab,lab[hits]))
            reach=marks[selected]
        else:reach=[]
        rr.append(dict(h=h,case=tag,i=i,axis=j,shift=d,extent=np.ptp(height),center_D5=len(u),
            center_HCP=int(sum(k[src]==2)),
            three_angles=' '.join(f'{w:.5f}' for w in angle(a@Z[j])),
            ids=' '.join(map(str,u+512)),src_angle=' '.join(f'{w:.5f}' for w in angle(a@ref)),
            within_angle=int(sum(angle(a@Z[j])<=12)),all_in_shifted=int(sum(good)),through_centers=len(reach),
            hit_ids=' '.join(map(str,np.asarray(reach,int)+512))))
    return rr
def run(h):
    q=dict(np.load(I/'start.npz'));x=np.load(I/f'H{h}.npz')['x'][3]
    ids,n,_,_=measure(x,q)
    a=n[np.isin(ids,G[:3])];assert len(a)==3
    ref=np.linalg.eigh(a.T@a)[1][:,-1]
    r=row(h,'donor_A',1800,x,q,G[:3],ref)+row(h,'initial_B',1800,x,q,G[3:],ref)
    for path in sorted(O.glob(f'branch{h}_*.npz')):
        z=np.load(path)
        for i,y in zip(z['saved'],z['x']):
            r+=row(h,path.stem.split('_')[1],i,y,q,G[3:],ref)
    return r
if __name__=='__main__':
    write('parallel',run(8)+run(9))
