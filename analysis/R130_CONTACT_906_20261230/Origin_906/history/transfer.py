"""New initial velocities only, original archived hypotheses fixed throughout."""
from direct import here,tab,save,key,concurrent,itertools,os,multiprocessing
def test(task):
    import numpy as np
    import intervene as T
    T.guard()
    rate,ref,seed,s=task
    def evolve(w):
        j=int(ref['port'])
        z=[(m,None if a==None else (a-j)%3,b) for m,a,b in T.dense.parse(w)]
        x,v=T.init(seed,1,1)
        md=T.MD(1/rate);d=[]
        for _ in range(16):
            z,x,v,o=T.L.tick(md,z,x,v,s,True,True)
            d.append((key(tuple(z)),x.copy(),v.copy(),o))
        md.close()
        return d
    a,b=[evolve(ref[w]) for w in 'wu']
    t=next((k for k in range(1,16) if a[k-1][0]==b[k-1][0]),0)
    R=ell=0
    if t:
        R=next((k for k in range(t+1,17) if a[k-1][0]!=b[k-1][0]),0)
        ell=next((k for k in range(t+1,17) if len(a[k-1][0])!=len(b[k-1][0])),0)
        assert R==next((k for k in range(t+1,17) if a[k-1][3][7]!=b[k-1][3][7]),0)
        assert np.any(a[t-1][2]!=b[t-1][2])
    row=dict(rate=rate,w=ref['w'],u=ref['u'],port=ref['port'],seed=seed,sign=s,meet=t,first_R=R,first_length=ell,
             same_times=int((t,R,ell)==tuple(int(ref[k]) for k in ('meet','first_R','first_length'))))
    for i,g in enumerate((a,b),1):
        row['W'+str(i)]=''.join(str(q[3][6])for q in g)
        row['R'+str(i)]=''.join(str(q[3][7])for q in g)
        row['words'+str(i)]='|'.join(q[3][0]for q in g)
    if t:assert row['W1'][:t]!=row['W2'][:t]
    return row
if __name__=='__main__':
    p=tab('pairs2048.csv')
    examples=[next(r for r in p if (r['w'],r['u'],r['sign'])==spec)
              for spec in [('56E80','59E80','1'),('539A0','593A0','-1')]]
    tasks=list(itertools.product([2048,1024],examples,range(90811,90827),[1,-1]))
    with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get('JOBS','5')),mp_context=multiprocessing.get_context('spawn'))as ex:
        out=[]
        for i,r in enumerate(ex.map(test,tasks),1):
            out.append(r)
            if i%16==0:print(i,flush=True)
        save('transfer.csv',out)
        print('different on refinement',sum(any(r[k]!=u[k] for k in r if k!='rate') for r,u in zip(out[:64],out[64:])))
        for n,r,s in itertools.product([2048,1024],examples,[1,-1]):
            rows=[x for x in out if x['rate']==n and x['w']==r['w'] and x['sign']==s]
            print(n,r['w'],s,len(rows),[sum(bool(x[k])for x in rows)for k in ['meet','first_R','first_length','same_times']])
