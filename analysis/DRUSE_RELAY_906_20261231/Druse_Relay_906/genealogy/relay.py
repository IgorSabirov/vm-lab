from inspect_graph import *
from itertools import combinations
INF=999999
def solve(frames,selection,line,col,src,dst,key):
    t=np.array(frames,np.int32)
    ptr=np.r_[0,np.cumsum([len(selection[i]) for i in t])].astype(np.int32)
    idx=np.concatenate([selection[i] for i in t]).astype(np.int32)
    x0,x1=selection[t[0]],selection[t[-1]]
    keep=line[x0[np.isin(col[x0],src).any(1)]]
    goal=line[x1[np.isin(col[x1],dst).any(1)]]
    L=int(line.max())+1
    cost=np.full(L,INF,np.int32);cost[keep]=0
    tree=np.full(L,-1,np.int32)
    log=np.empty((len(idx),4),np.int32)
    lib=ct.CDLL(str(D/'relay.so'))
    f=lib.solve;f.restype=ct.c_int
    arrays=[line,key,t,ptr,idx,cost,tree,log]
    f.argtypes=[ct.c_int]*5+[ct.c_void_p]*len(arrays)+[ct.c_int]
    assert all(a.dtype==np.int32 and a.flags.c_contiguous for a in arrays)
    m=f(L,len(t),len(line),key.shape[1],int(key.max())+1,*[a.ctypes.data for a in arrays],len(log))
    assert m>=0
    goal_cost=cost[goal]
    best=int(goal_cost.min());ix=goal[np.argmin(goal_cost)]
    route=[]
    if best<INF:
        j=tree[ix]
        while j>=0:
            i,a,b,j=log[j]
            assert ix==b
            active=selection[i]
            x,y=[col[active[line[active]==l][0]] for l in (a,b)]
            u=np.intersect1d(x,y)
            route.append(dict(frame=i,old=a,new=b,shared=len(u),old_ids=' '.join(map(str,x)),new_ids=' '.join(map(str,y))))
            ix=a
        assert ix in keep and len(route)==best
        route=route[::-1]
        assert np.all(np.diff([z['frame'] for z in route])*np.sign(t[-1]-t[0])>0)
    return dict(src=len(keep),dst=len(goal),reached=int(sum(goal_cost<INF)),changes=best if best<INF else -1),route
def compute(h):
    v=np.loadtxt(I/f'paths{h}.csv.gz',delimiter=',',skiprows=1)
    line=np.ascontiguousarray(v[:,0],dtype=np.int32)
    a,b=v[:,2],v[:,3]
    col=np.sort(v[:,4:].astype(np.int64),axis=1)
    assert np.all(col<2048) and np.all(np.diff(col,axis=1)>0)
    # Verify each line covers exactly one connected interval.
    ids,idx=np.unique(line,return_index=True);mark=np.flatnonzero(np.diff(line)==0)
    assert len(ids)==len(v)-len(mark) and np.all(a[mark+1]==b[mark])
    full=0;swaps=0
    for x in np.split(col,idx[1:]):
        if len(x)==1:continue
        swaps+=1
        sets=list(map(set,x))
        assert all(len(i&j)==3 for i,j in zip(sets,sets[1:]))
        full+=int(any(not (u&j) for n,u in enumerate(sets) for j in sets[n+1:]))
    print('base',h,len(ids),swaps,full,flush=True)
    assert (len(ids),swaps,full)=={8:(48252,15112,10),9:(48546,14983,8)}[h]
    kmap={}
    for k in range(1,5):
        packed=np.stack([col[:,j]@(2048**np.arange(k)) for j in combinations(range(4),k)],axis=1)
        kmap[k]=np.ascontiguousarray(np.unique(packed,return_inverse=True)[1].reshape(packed.shape),dtype=np.int32)
    seqs={(first,step):[*range(first,6247,step),6247] for first in [1710,1800] for step in [60,30,120]}
    selection={}
    for i in sorted(set().union(*seqs.values())):
        t=round(.002*i,3)
        active=np.flatnonzero((a<=t)&((b>t)|((b==t)&(i==6247))))
        assert len(np.unique(line[active]))==len(active)
        selection[i]=active
    rows=[];routes=[]
    for (first,step),seq in seqs.items():
        for k in range(1,5):
            pro=dict(h=h,first=first,step=step,k=k)
            args=[selection,line,col];u,w=G[:3]+512,G[3:]+512
            z,path=solve(seq,*args,u,w,kmap[k])
            check,rev=solve(seq[::-1],*args,w,u,kmap[k])
            assert z['changes']==check['changes']
            assert all(p['shared']>=k for p in path)
            rows.append(dict(**pro,**z,reverse=check['changes']))
            routes.extend(dict(**pro,**p) for p in path)
            if step==60:print(rows[-1],flush=True)
    return rows,routes
if __name__=='__main__':
    subprocess.run(['g++','-O3','-std=c++17','-shared','-fPIC','relay.cpp','-o',str(D/'relay.so')],check=True)
    for name,(a,b) in zip(['relay','routes'],zip(compute(8),compute(9))):write(name,a+b)
