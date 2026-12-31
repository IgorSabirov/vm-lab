"""Static observers. Run from the unpacked parent's contact directory."""
from run import *
from area import area
import csv
import stack, lab, five
from layers import align, candidates, choose, template
from scipy.spatial.distance import cdist

@lru_cache(None)
def reference(root):
    x,n,ix,c,r=geom(root)
    q,T=choose(candidates(x[0]),m=3)
    i=np.argmin(np.linalg.norm(x[0,q],axis=1))
    assert ix[q[i]]==c and abs(T[i,2]@n)>.96
    return T[i]

def scan(z,n,T):
    q,A=choose(candidates(z),m=3)
    refs=np.broadcast_to(T,A.shape)
    same=align(refs,A,1)
    opposite=align(refs,A,-1)
    valid=abs(A[:,2]@n)>=np.cos(np.deg2rad(12))
    h=z[q]@n
    ok=valid&(abs(h)<=.55)
    cen=q[ok];d,js=cKDTree(z).query(z[cen,None]+template@A[ok])
    assert (d<=.2700000001).all()
    groups={int(a):tuple([int(a)]+list(map(int,l))) for a,l in zip(cen,js)}
    assert all(len(set(g))==19 for g in groups.values())
    return dict(full=len(q),plane=len(cen),five=int(len(cen)>=3),same=int((same&ok).sum()),
            opposite=int((opposite&ok).sum()),minus=int((valid&(abs(h+1.8)<=.55)).sum()),
            plus=int((valid&(abs(h-1.8)<=.55)).sum()),Cids=ex.ids(cen)),groups

def preserved(z,ij):
    return int(np.count_nonzero(np.linalg.norm(z[ij[:,0]]-z[ij[:,1]],axis=1)<=1.35))

def common_psi(y,B,ref,j):
    w=stack.contact(y,B,ref,j)
    return dict(own=(w['top']*(1-2*(j&1))+w['low']*(1-(j&2)))*.5,
        other=(w['top']*(1-(j&2))+w['low']*(1-2*(j&1)))*.5,
        accuracy=(w['ok_top']+w['ok_low'])*.5,**w)

def analyze(t):
    root,b,j,h,s=t
    fn=file(t)
    meta=dict(root=root,b=b,j=j,step=h,setting=s)
    with fn.with_suffix('.csv').open() as f:
        out=list(csv.DictReader(f))
    with np.load(fn) as w:
        X=w['x'];F=w['F']
    x,n,ix,c,r=geom(root)
    use=r<RADIUS[s[1]]
    core=r[use]<2.65
    m=int(sum(use))
    xi=X[0,:m]
    assert np.array_equal(xi,x[j,use])
    assert np.array_equal(X[-1,m:],F[0]) and len(F[0])==1450
    base=cKDTree(xi).query_pairs(1.35,output_type='ndarray')
    inner=base[core[base].all(1)]
    seed=ex.look(xi)[5]
    B=stack.axis(n);ref=stack.psi(x[0,use],B)
    assert min(len(x),abs(ref[0][0]),abs(ref[1][0]))>1.e-7
    trace=[];powers=[];sites=[]
    def add(k,time,y):
        v=common_psi(y,B,ref,j)
        powers.append(dict(**meta,part=k,t=round(time,1),**v))
        return v
    for i,coords in enumerate(X):
        d=coords[:m];g=coords[m:];ts=i*6
        R,a,rms=ex.fit(xi,d)
        Rc,ac,rmsc=ex.fit(xi[core],d[core])
        pr=preserved(d,base);pc=preserved(d,inner)
        ks,_,_,_,_,ds,_=ex.look(d)
        dsame=np.intersect1d(ds,seed)
        w=area(coords,m)
        if i==10:
            test=area(coords,m,1024)
            assert test['pairs']==w['pairs']
            area1024=test['area']
        trace.append(dict(**meta,t=ts,m=m,core=int(sum(core)),bonds=len(base),kept=pr,
           keep=pr/len(base),core_bonds=len(inner),core_kept=pc,core_keep=pc/len(inner),
           rms=rms,rmscore=rmsc,crystalline=int(sum(ks>0)),donor_D5=len(ds),
           init_D5=len(seed),retained_D5=len(dsame),retained_ids=ex.ids(dsame),**w))
        donor=add('donor',ts,d@R+a)
        gas=add('new',ts,g@R+a)
        if i==0:assert donor['accuracy']==1
    z=F[0]
    comp=ex.largest(z)
    near=cKDTree(d).query(z)[0]<2.30
    T=reference(root)
    for k,f in enumerate(F):
        H,l,_=ex.reg(z,f,comp)
        pos=(f@H+l)@R+a
        clock=60+k*1.2
        total=add('free',clock,pos)
        fixed=add('lab',clock,f)
        small=add('near',clock,pos[near])
        far=add('far',clock,pos[~near])
        if k in [0,len(F)-1]:
            q,groups=scan(pos,n,T)
            for atom,group in groups.items():
                sites.append(dict(**meta,t=round(clock,1),center=atom,near_sites=int(sum(near[list(group)])),sites=ex.ids(group)))
            if k==0:start=q;before=groups;atcut=total
    if s=='CL':
        v=five.compute(fn)
        assert all(q[k]==v[k] for k in ('full','plane','same','opposite','minus','plus'))
    both=set(groups)&set(before)
    same19=[a for a in both if set(groups[a])==set(before[a])]
    old=set().union(*before.values())
    untouched=[a for a in groups if old.isdisjoint(groups[a])]
    idx=[set(map(int,r['pids'].split())) for r in out]
    stable=sorted(set.intersection(*idx))
    e=out[-1]
    corecheck=ex.measure(f,n,H@Rc,l@Rc+ac)
    fixedD=lab.calculate(fn)
    yc=int(corecheck['Y'])
    labY=int(fixedD['initial'])
    if s[1]=='S':assert int(e['Y'])==yc
    assert abs(rms-float(e['rms']))<1e-8
    assert abs(atcut['own']-gas['own'])<1e-9
    tail=trace[-1]
    row=dict(**meta,R=RADIUS[s[1]],m=m,Y=int(e['Y']),event=int(e['event']),links=int(e['links']),
        connected=int(int(e['links'])>=3),Yids=e['pids'],D=int(e['anyD']),body=int(e['body']),
        Ypre=int(out[0]['Y']),Ycut=int(out[1]['Y']),Ycore=yc,core_event=int(yc>=3),
        Ylab=labY,lab_event=int(labY>=3),Yperp=fixedD['lateral'],perp_event=fixedD['lateral_event'],
        lab_unrestricted=fixedD['initial_unrestricted'],lab_any=fixedD['initial_eventsAnywhere'],
        stableY=len(stable),stableY_event=int(len(stable)>=3),stable_ids=ex.ids(stable),
        startplane=start['plane'],startids=start['Cids'],**q,
        same_center=len(both),fixed19=len(same19),fixed19ids=ex.ids(sorted(same19)),
        disjoint=len(untouched),disjointids=ex.ids(sorted(untouched)),
        D5init=len(seed),D5end=len(ds),D5ret=len(dsame),keep=tail['keep'],core_keep=tail['core_keep'],
        rms=rms,rmscore=rmsc,area=tail['area'],area1024=area1024,
        area_mean=float(np.trapezoid([r['area'] for r in trace])/10),pairs=tail['pairs'],
        touched=tail['touched'],touched_g=tail['touched_g'],n_near=int(sum(near)),
        tilt=np.degrees(np.arccos(np.clip(abs(n@R@n),0.,1.))),
        shift=abs(a@n),drift=float(e['drift']))
    for kind,w in [('donor',donor),('cut',atcut),('free',total),('lab',fixed),('near',small),('far',far)]:
        row.update({kind+'_'+key:w[key] for key in ['own','other','accuracy','ok_rel','P']})
    return row,trace,powers,sites

def publish(data,pre=''):
    for idx,name in enumerate(['cases','growth','orientation','sites']):
        rows=[r[idx] for r in data] if idx==0 else [line for r in data for line in r[idx]]
        if rows:ex.savecsv(OUT/'results'/(pre+name+'.csv'),rows)

if __name__=='__main__':
    todo=jobs()
    if len(sys.argv)>1:todo=todo[:int(sys.argv[1])]
    with ProcessPoolExecutor(int(os.environ.get('WORKERS','8'))) as p:
        data=[]
        for i,v in enumerate(p.map(analyze,todo),1):
            data.append(v)
            if i%40==0:print('Analyzed',i,flush=True)
    publish(data,'' if len(todo)==len(jobs()) else 'partial_')
