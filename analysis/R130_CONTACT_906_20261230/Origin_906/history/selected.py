"""Post-transfer display. Recompute the six merged examples without fitting any tests."""
from direct import tab,save,concurrent,multiprocessing,os
def compute(q):
    import intervene as T
    import numpy as np
    from twins import key
    T.guard()
    n,s,j,seed=map(int,[q[k]for k in ('rate','sign','port','seed')])
    branches=[]
    for idx,name in enumerate(['w','u'],1):
        z=[(m,None if a is None else (a-j)%3,b)for m,a,b in T.dense.parse(q[name])]
        x,v=T.init(seed,1,1)
        md=T.MD(1/n);paths=[]
        for k in range(16):
            z,x,v,r=T.L.tick(md,z,x,v,s,True,True)
            assert [r[0],str(r[6]),str(r[7])]==[q['words'+str(idx)].split('|')[k],q['W'+str(idx)][k],q['R'+str(idx)][k]]
            paths.append((key(tuple(z)),x.copy(),v.copy(),r))
        branches.append(paths)
        md.close()
    rows=[]
    for k,(p,a) in enumerate(zip(*branches),1):
        row={f:q[f] for f in ('seed','sign','port','w','u','rate','meet','first_R','first_length')}
        row.update(k=k,named_equal=int(p[0]==a[0]),dx=np.max(abs(T.wrap(p[1]-a[1]))),dv=np.max(abs(p[2]-a[2])))
        for i,u in [('1',p),('2',a)]:
            r=u[-1]
            row.update({'ring'+i:r[0],'W'+i:r[6],'R'+i:r[7],'test'+i:r[8]if r[4] else '','L'+i:r[1]})
        rows.append(row)
    return rows
if __name__=='__main__':
    args=[r for r in tab('transfer.csv')if int(r['meet'])]
    with concurrent.futures.ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('spawn'))as pool:
        save('selected.csv',[x for part in pool.map(compute,args)for x in part])
