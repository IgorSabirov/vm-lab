"""Additional predeclared geometry control. The run uses the original loop.tick unchanged."""
from probe import *
def cold_one(args):
    n,seed,s,j,word,J=args
    x,v=init(seed,0,0);v*=J/1024
    xstart=x.copy()
    z=[(m,None if a is None else (a-j)%3,b)for m,a,b in parse(word)]
    md=MD(1/n);md.reset(x,s*v)
    gap=min(abs(distances(x)-rc));track=[];end=[]
    with tempfile.TemporaryDirectory()as td:
        file=Path(td)/'max.txt'
        md.l.commands_string(f"""compute rel all displace/atom
compute maxdist all reduce max c_rel[4]
fix check all ave/time 1 1 1 c_maxdist file {file} format " %.17g" """)
        for k in range(1,17):
            z,x,v,r=old.tick(md,z,x,v,s,True,True)
            end.append(np.max(np.linalg.norm(wrap(x-xstart),axis=1)))
            track.append(dict(rate=n,seed=seed,sign=s,port=j,start=word,J=J,k=k,
                      named=str(tuple(old.canon(z))),ring=r[0],length=r[1],W=r[6],R=r[7],test=r[8],r=r[9]))
        md.close()
        times,disp=np.loadtxt(file).T
    assert np.array_equal(times,np.arange(2*n+1)),times
    assert np.max(abs(disp[n//8::n//8]-end))<1e-10
    for i,q in enumerate(track):
        q.update(max_shift=max(disp[n*i//8:n*(i+1)//8+1]),gap=gap)
    return track
def cmp(a,b):
    eq=[p['named']==q['named'] for p,q in zip(a,b)]
    first=next((k+1 for k,x in enumerate(eq[:-1]) if x),0)
    R=ell=0
    if first:
        R=next((k+1 for k in range(first,16) if not eq[k]),0)
        ell=next((k+1 for k in range(first,16) if a[k]['length']!=b[k]['length']),0)
        assert R==next((k+1 for k in range(first,16) if a[k]['R']!=b[k]['R']),0)
        assert any(u['W']!=v['W'] for u,v in zip(a[:first],b[:first]))
    t=a[0]
    return dict(rate=t['rate'],seed=t['seed'],sign=t['sign'],w=t['start'],u=b[0]['start'],meet=first,first_R=R,first_length=ell,
                gap=t['gap'],max_shift=max(x['max_shift'] for x in a+b),
                lengths=f"{a[ell-1]['length']}/{b[ell-1]['length']}" if ell else '')
def main():
    sample=[(int(q['seed']),int(q['sign']),int(q['port']),q['w'],q['u'])for q in table('source/history/transfer.csv') if q['rate']=='2048']
    data=[];cases=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=int(os.environ.get('JOBS','5')),mp_context=multiprocessing.get_context('spawn'))as ex:
        simple=[(n,90816,s,0,'2D2540',j)for n,s,j in itertools.product([2048,1024,4096],[-1,1],[1,-1])]
        for a in ex.map(cold_one,simple):
            data.extend(a)
            print('simple',a[0]['rate'],a[0]['sign'],a[0]['J'],a[0]['ring'],max(q['max_shift']for q in a),a[0]['gap'],flush=True)
        def run(sample,n):
            args=[(n,i,s,p,x,1)for i,s,p,w,u in sample for x in (w,u)]
            paths=list(ex.map(cold_one,args))
            out=[]
            for key,a,b in zip(sample,paths[::2],paths[1::2]):
                data.extend(a+b)
                t=cmp(a,b);cases.append(t)
                if t['first_length']:out.append(key)
            print(n,len(sample),len(out),flush=True)
            return out
        good=run(sample,2048)
        write('cold_cases.csv',cases);write('cold_steps.csv',data)
        for n in [1024,4096]:run(good,n)
    write('cold_cases.csv',cases);write('cold_steps.csv',data)
if __name__=='__main__':main()
