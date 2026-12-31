from sensitivity import *
from scipy.spatial.distance import pdist
from detect import look
from grains import _polar
from itertools import combinations
def compiletest():
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-ffp-contract=off','-fno-math-errno','-shared','-fPIC','finite.cpp','-o',str(D/'finite.so')],check=True)
def call(x,v,th,steps):
    z=ct.CDLL(str(D/'finite.so')).branch
    z.argtypes=[ct.c_int]*4+[ct.c_void_p]*6;z.restype=ct.c_int
    save=np.zeros(max(steps)+1,np.int32);save[steps]=1
    y=np.empty((len(steps),)+x.shape);m=np.zeros(1)
    assert v.flags.c_contiguous and th.flags.c_contiguous and x.flags.c_contiguous
    n=z(len(x),20,A,max(steps),*[t.ctypes.data for t in (x,v,th,save,y,m)])
    assert n==len(steps),(n,len(steps))
    return y,m.item()
def checkpoint(h):
    x=np.load(I/f'H{h}.npz')
    X,V=np.empty((2,)+x['x'][0].shape),np.empty((2,)+x['v'][0].shape)
    th=np.empty((15,7));a,b=x['x'][0],x['v'][0]
    u=ct.CDLL(str(D/'finite.so')).run_lj
    i,v,d=ct.c_int,ct.c_void_p,ct.c_double
    u.argtypes=[i,v,v,d,i,i,i,i,d,d,v,v,v];u.restype=ct.c_int
    assert not u(len(a),a.ctypes.data,b.ctypes.data,.002,120,15,15,75,.215,.62,X.ctypes.data,V.ctypes.data,th.ctypes.data)
    assert np.array_equal(th,x['th'][:15]) and np.array_equal(X[-1],x['x'][3])
    return X[-1],V[-1],np.ascontiguousarray(x['th'])
def foreign(x,nbr):
    valid=np.setdiff1d(np.arange(len(x)),np.concatenate(support(nbr)))
    near=cKDTree(x[valid]).query_ball_tree(cKDTree(x[valid]),max(pdist(x[G[:3]]))+.25)
    triples=np.array([(i,j,k) for i,z in enumerate(near) for j,k in combinations(sorted(i2 for i2 in z if i2>i),2) if j in near[k]],dtype=int)
    tr=np.vstack((G[:3],valid[triples]))
    U=x[tr];sides=np.sort(norm(U-U[:,[1,2,0]],axis=2),axis=1)
    dist=np.sort(norm(U-x[G[3:]].mean(0),axis=2),axis=1)
    scores=norm(np.c_[sides-sides[0],dist-dist[0]],axis=1)
    sel=np.argmin(scores[1:])+1
    return tr[sel],scores[sel]
def pair(x,v,ids):
    Q=basis(x,v,ids)
    vel=v[ids].ravel();u=vel-Q[:,:6]@(Q[:,:6].T@vel)
    a=np.random.default_rng(3181906).normal(size=9);w=a-Q@(Q.T@a)
    theta=2*np.arcsin(.1/(2*norm(u)))
    for sign in [-1,1]:
        z=v.copy();z[ids]+=((np.cos(theta)-1)*u+sign*np.sin(theta)*norm(u)*w/norm(w)).reshape(-1,3)
        yield sign,z
def counts(x,q):
    k,_,tr,_,err,ids,n=look(x)
    y=x[q['b']];a=q['xb']-q['xb'].mean(0);b=y-y.mean(0)
    U=_polar(b.T@a);R=U@q['R0'];d=(q['xb'].mean(0)-y.mean(0)@U)@q['R0']+q['d0']
    Y=x[ids]@R+d;Z=q['N']
    hits=(abs(n@R@Z.T)>=np.cos(np.deg2rad(12)))&(abs(Y@Z.T)<=.55)&(norm(Y,axis=1)[:,None]<=5)
    h=ids[hits[:,2]]
    return dict(n0=int(hits[:,0].sum()),n2=len(h),marked=int(np.isin(G[3:],h).sum()),label=''.join('UFH'[i] for i in k[G[3:]]),ids=' '.join(map(str,h+512)),C=terminal(x)[0])
def run(h):
    X,nbr,_=get(h)
    q=dict(np.load(I/'start.npz'));x,v,th=checkpoint(h)
    f,d=foreign(x,nbr[A]);a=G[:3]
    cases=[('zero',0,[],v)]+[(name,s,ids,z) for name,ids in [('source',a),('foreign',f)] for s,z in pair(x,v,ids)]
    steps=sorted([6247]+list(range(2400,12001,600)))
    print('start',h,a+512,f+512,d,flush=True)
    inputs=[];out=[];baseline=X[steps]
    for name,sign,ids,w in [('archive',0,[],v)]+cases:
        if name=='archive':y=baseline;m=0
        else:y,m=call(x,w,th,steps)
        dv=w-v
        err=dict(P=norm(dv.sum(0)),L=norm(np.cross(x,dv).sum(0)),K=abs(((w+v)*dv).sum())*.5)
        assert max(err.values())<1e-12 and abs(norm(dv)-.1*abs(sign))<1e-12
        key=dict(h=h,patch=name,sign=sign)
        inputs.append(dict(**key,ids=' '.join(str(j+512) for j in ids),deviation=d if name=='foreign' else 0,max_drift=m,delta=norm(dv),**err))
        if name=='zero':null=y
        for i,z in zip(steps,y):
            if name=='archive':diff=0
            else:diff=norm(z[G[3:]]-null[steps.index(i),G[3:]])
            out.append(dict(**key,i=i,t=round(i*.002,3),**counts(z,q),distB=diff,error_to_arch=norm(z-X[i],axis=1).max()))
            if i in (7800,12000):print(out[-1],flush=True)
        write(f'finite_actions{h}',inputs);write(f'finite_events{h}',out)
        if name!='archive':
            np.savez_compressed(O/f'branch{h}_{name}{sign}.npz',ids=np.int32(ids)+512,dv=dv,steps=steps,x=y[[steps.index(k) for k in (6247,7800,12000)]],saved=np.array([6247,7800,12000]))
    return out
if __name__=='__main__':
    import sys
    compiletest()
    if len(sys.argv)>1:run(int(sys.argv[1]))
    else:
        for h in (8,9):run(h)
