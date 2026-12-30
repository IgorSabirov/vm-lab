"""Retrospective check of legacy data only. Rerun old Trace integrator on one pair per prior mechanical prefix class."""
import sys,os,csv,concurrent.futures,itertools,multiprocessing
from pathlib import Path
here=Path(__file__).resolve().parent
os.chdir(here)
sys.path.insert(0,str(here.parent/'traces'))
from twins import tab,save,key
def replay(task):
    import numpy as np
    import intervene as T
    T.guard()
    rate,r=task
    seed,s,j=map(int,(r['seed'],r['sign'],r['port']))
    def branch(start):
        x,v=T.init(seed,1,1)
        md=T.MD(1/rate)
        # Relabel the archived choice exactly as in Memory_906/sweep/direct.py
        z=[(m,None if a==None else (a-j)%3,b) for m,a,b in T.dense.parse(start)]
        path=[]
        for k in range(16):
            z,x,v,obs=T.L.tick(md,z,x,v,s,True,True)
            path.append((key(tuple(z)),x.copy(),v.copy(),obs))
        md.close()
        return path
    a,b=branch(r['w']),branch(r['u'])
    def first(f,lo=1):
        return next((k for k,(p,q)in enumerate(zip(a,b),1) if k>=lo and f(p,q)),0)
    t=first(lambda p,q:p[0]==q[0])
    R=first(lambda p,q:p[0]!=q[0],t+1)
    ell=first(lambda p,q:len(p[0])!=len(q[0]),t+1)
    assert (t,R,ell)==tuple(int(r[f])for f in ('meet','first_R','first_length'))
    assert R==first(lambda p,q:p[3][7]!=q[3][7],t+1)
    if R:
        for m,n in [(a,'test1'),(b,'test2')]:
            assert abs(m[R-1][3][8]-float(r[n]))<1e-8
    for m,n in [(a,'wr1'),(b,'wr2')]:
        assert ''.join(str(u[3][6])for u in m[:t])==r[n]
    rows=[]
    for k,(p,q) in enumerate(zip(a,b),1):
        row={field:r[field]for field in ('seed','sign','pattern','port','w','u')}
        row.update(rate=rate,k=k,meet=t,first_R=R,first_length=ell,named_equal=int(p[0]==q[0]),
                   dx=np.max(abs(T.wrap(p[1]-q[1]))),dv=np.max(abs(p[2]-q[2])))
        if k==t:assert row['dv']>0
        for name,o in [('1',p),('2',q)]:
            v=o[3]
            row.update({'ring'+name:v[0],'W'+name:v[6],'R'+name:v[7],'test'+name:v[8] if v[4] else '',
                       'L'+name:v[1]})
        rows.append(row)
    return rows
def chosen(rate):
    groups={}
    for r in tab(f'pairs{rate}.csv'):
        g=(r['seed'],r['sign'],*sorted((r['wr1'],r['wr2'])))
        groups.setdefault(g,[]).append(r)
    def priority(r):
        return (r['u'] in r['w']*2, not int(r['first_length']),not int(r['first_R']),-int(r['first_R']),int(r['first_length']),r['w'],r['u'],int(r['port']))
    return [min(g,key=priority) for g in groups.values()]
if __name__=='__main__':
    tasks=[(n,r) for n in [2048,1024]for r in chosen(n)]
    print('selected',len(tasks),flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get('JOBS','6')),mp_context=multiprocessing.get_context('spawn'))as ex:
        out=[]
        for i,rows in enumerate(ex.map(replay,tasks),1):
            out.extend(rows)
            if i%10==0:print('pairs',i,flush=True)
        save('direct.csv',out)
