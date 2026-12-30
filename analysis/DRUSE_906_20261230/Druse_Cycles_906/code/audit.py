"""Independent endpoint and tree checks. Run with Python, NumPy, SciPy.
Does not import the simulation code or LAMMPS. No time evolution is replayed.
"""
from pathlib import Path
from hashlib import sha256
from collections import Counter
import csv
import json
import sys
import numpy as np
from scipy.spatial.distance import pdist, squareform, cdist

BASE = Path(__file__).resolve().parents[1]
INPUT_IDS = (
    "3501147e27c5581e17910917b3f5f8f6f3c63ab6ba8b29492a880dc57f25cd5c",
    "55ba50e3f366edc6155747c3e6b3ecc09c7182eace96ae8fd7250ea90debc2e9",
    "46617281a72f7575d9edcd98d18da26960bc59dc320431b907c24b9c9c46f6d1",
    "8e51dbc776fa47950704e087d9ccc76327820f35840c1ffec648257de08a4c3d",
)
RC = 2.3
DURATION = 9.6

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def clusters(d, cut):
    """BFS on a full Boolean adjacency matrix, tied masses ordered by first atom."""
    adj = squareform(d <= cut)
    remaining = np.ones(len(adj), dtype=bool)
    parts = []
    while remaining.any():
        frontier = np.array([remaining.argmax()])
        member = np.zeros(len(adj), dtype=bool)
        while frontier.size:
            member[frontier] = True
            remaining[frontier] = False
            frontier = np.flatnonzero(remaining & adj[frontier].any(0))
        parts.append(np.flatnonzero(member))
    return sorted(parts, key=len, reverse=True)

def energy(d, v):
    """Total LJ energy, force and potential shifted to zero at RC."""
    r = d[d < RC]
    pot = 4 * (r**-12 - r**-6 - RC**-12 + RC**-6)
    pot -= (r - RC) * 24 * (RC**-7 - 2*RC**-13)
    return pot.sum() + 0.5 * np.sum(v*v)

def center(a):
    return a - np.mean(a, axis=0)

def T(v):
    return np.sum(center(v)**2) / (3*(len(v)-1))

def invariant_tests(node, x, v, dv, bx, bv, d, bd):
    n = len(x)
    w = v + dv
    rec = dict(
        net_impulse=np.linalg.norm(np.sum(dv, axis=0)),
        abs_dP=np.linalg.norm(bv.sum(0)-w.sum(0)),
        abs_dL=np.linalg.norm(np.cross(bx,bv).sum(0)-np.cross(x,w).sum(0)),
        abs_dCOM=np.linalg.norm(bx.mean(0)-x.mean(0)-DURATION*w.mean(0)),
        delta_E_per_atom=(energy(bd,bv)-energy(d,w))/n,
        injected_per_atom=(np.sum(w*w)-np.sum(v*v))/(2*n),
    )
    # P and L refer to all atoms after injecting the prescribed external impulse.
    # Energy is the endpoint drift of the free NVE segment, not a bound at all steps.
    for key, tol in dict(net_impulse=1e-8, abs_dP=1e-8, abs_dL=1e-7, abs_dCOM=1e-9,
                         delta_E_per_atom=2e-3).items():
        check(abs(rec[key]) < tol, (node, key, rec[key]))
    return rec

def equal(a,b,key):
    check(np.array_equal(a,b), key)

def seed_and_growth(node, data, parent, ix):
    equal(data['ix'],ix, (node, 'fragment ids'))
    gx,gv,fx,fv = (data[k] for k in ('gx','gv','fx','fv'))
    check(gx.shape==gv.shape==fx.shape==fv.shape, (node, 'full shape'))
    n=len(ix)
    for i,g in enumerate((gx,gv)):
        equal(g[:n],center(parent[i][ix]), (node,'fragment recenter',i))
    bath=gx[n:]
    check(len(bath)>1, (node, 'bath size'))
    check(pdist(bath).min()>=1.04-1e-12, (node,'bath distance'))
    check(cdist(gx[:n],bath).min()>=1.14-1e-12, (node,'bath vs fragment'))
    check(abs(T(gv[n:])-.25)<1e-12, (node,'bath temperature'))
    check(np.linalg.norm(gv[n:].sum(0))<1e-8, (node,'bath momentum'))
    check(np.linalg.norm(np.cross(bath,gv[n:]).sum(0))<1e-7, (node,'bath angular momentum'))
    fac=data['fac']
    check(fac.shape==(275,) and np.all(fac>0), (node,'thermostat schedule'))
    check(np.linalg.norm(fv.sum(0)-gv.sum(0))<1e-8, (node,'momentum across growth'))
    check(np.linalg.norm(fx.mean(0)-gx.mean(0)-66*gv.mean(0))<1e-9, (node,'COM across growth'))
    # Global scalar thermostat acts on velocities relative to COM.
    L_start=np.cross(center(gx), center(gv)).sum(0)
    L_end=np.cross(center(fx), center(fv)).sum(0)
    check(np.linalg.norm(L_end-L_start*np.prod(fac))<1e-7, (node,'thermostat angular momentum'))
    keep=clusters(pdist(fx),1.48)[0]
    equal(keep,data['keep'],(node,'final component'))
    equal(fx[keep],data['x'],(node,'positions'))
    equal(fv[keep],data['v'],(node,'velocities'))
    return len(gx),len(ix),len(bath)


def inspect_bath(node, data, n):
    """Independent greedy reconstruction of the positions and projected velocities."""
    K=int(node[0])
    seed = 9061230 + K*10**6 + int('1'+node[2:])
    check(int(data['seed']) == seed, (node, 'seed'))
    y = data['gx'][:n]
    m = 1672 - n
    check(len(data['gx'])==1672, (node,'bath population'))
    check(m>=4, (node,'small bath requires separate check'))
    rng = np.random.default_rng(seed)
    # Search the first candidates in chunks rather than building neighbor lists.
    z = rng.uniform(-10.5,10.5,(30000,3))
    z = z[np.sum(z*z,axis=1)<10.5**2]
    gas = np.empty((m,3))
    used=0
    for a in range(0,len(z),512):
        test=z[a:a+512]
        ok=cdist(test,y,'sqeuclidean').min(1) > 1.14**2
        if used:
            ok &= cdist(test,gas[:used],'sqeuclidean').min(1) > 1.04**2
        test=test[ok]
        if not len(test):
            continue
        allowed=cdist(test,test,'sqeuclidean')>1.04**2
        alive=np.ones(len(test),dtype=bool)
        for j in range(len(test)):
            if alive[j]:
                gas[used]=test[j]
                used+=1
                alive &= allowed[j]
                if used==m:
                    break
        if used==m:
            break
    check(used==m,(node,'could not reconstruct bath'))
    equal(gas,data['gx'][n:],(node,'bath positions'))
    # Fit the best rigid rotation by least squares, without an inertia tensor.
    cols=np.array([np.cross(e,center(gas)).ravel() for e in np.eye(3)]).T
    g = center(rng.standard_normal((m,3))).ravel()
    g -= cols @ np.linalg.lstsq(cols,g,rcond=None)[0]
    g *= (1 if node[1]=='p' else -1)*np.sqrt(.25*(3*m-3))/np.linalg.norm(g)
    check(np.max(np.abs(g-data['gv'][n:].ravel()))<1.e-12,(node,'bath velocities'))

def inspect_heat(node, data):
    f=data['fac']
    rates=np.repeat([.62,.6],[250,25])
    target=np.repeat([.222,.055],[250,25])
    Ti,T0,E,Q=data['thermo'].T
    equal(T0,target,(node,'temperature targets'))
    check((Ti>0).all(),(node,'T positive'))
    expectedQ=1.5*(len(data['gx'])-1)*rates*(T0-Ti)
    check(np.max(np.abs(Q-expectedQ)) < 1e-9,(node,'heat'))
    check(np.max(np.abs(f**2-((1-rates)+rates*T0/Ti))) < 1e-12,(node,'scale'))
    check(abs(E[-1]+Q[-1]-energy(pdist(data['fx']),data['fv']))<1e-7,(node,'end energy'))
    check(abs(T(data['fv'])-Ti[-1]*f[-1]**2)<1e-12,(node,'end temperature'))

def measurements(d, bd, sizes):
    n=sum(sizes)
    vals={'N':n, 'largest':sizes[0], 'L':sizes[0]/n,
          'C':sum(s*(s-1) for s in sizes)/(n*(n-1)),
          'nparts':len(sizes), 'n40':sum(s>=40 for s in sizes),
          'small':sum(s for s in sizes if s<40)}
    for cut, label in [(1.30,'S130'),(1.35,'S'),(1.40,'S140')]:
        old=d<=cut
        k=int(np.count_nonzero(old))
        kept=int(np.count_nonzero(old & (bd<=cut)))
        vals[label]=kept/k
        if label=='S':
            vals.update(contacts=k, kept=kept)
    return vals

def losses(d, bd, parts):
    # Each retained contact belongs to a single component since 1.35 < 2.30.
    old=squareform(d<=1.35)
    lost=old & ~squareform(bd<=1.35)
    labels=np.empty(len(lost),dtype=np.int32)
    for i,p in enumerate(parts):
        labels[p]=i
    a,b=np.nonzero(np.triu(lost,k=1))
    across=int(np.count_nonzero(labels[a]!=labels[b]))
    return dict(across=across,within=len(a)-across,
                all_old_neighbors=float((~lost.any(axis=1)).mean()))

def inspect_node(node, data, parent, ix, weight):
    for key, a in data.items():
        check(np.isfinite(a).all(),(node,key,'nonfinite'))
    x,v,dv,bx,bv=(data[k] for k in ('x','v','dv','bx','bv'))
    check(x.shape==v.shape==dv.shape==bx.shape==bv.shape==(len(x),3),(node,'shape'))
    if len(node)==2:
        with np.load(BASE/'input'/f'p{node[0]}m_vac.npz') as inp:
            root=clusters(pdist(inp['x'][-1]),1.48)[0]
            equal(root,data['keep'],(node,'root ids'))
            equal(x,inp['x'][-1][root],(node,'root coordinates'))
            equal(v,inp['v'][-1][root]*(1 if node[1]=='p' else -1),(node,'root velocities'))
        if node=='0p':
            with np.load(BASE/'input'/'p0m_vac-break.npz') as ref:
                for k, q, z in [('x',x,bx),('v',v+dv,bv)]:
                    check(ref[k][0].tobytes()==q.tobytes(), ('parent archive',k,'before'))
                    check(ref[k][-1].tobytes()==z.tobytes(), ('parent archive',k,'after'))
        fragment=0
    else:
        _,fragment,_=seed_and_growth(node,data,parent,ix)
        inspect_heat(node,data)
        inspect_bath(node,data,fragment)
    axis=np.array([10.,2.,1.])/np.sqrt(105)
    raw=2.15*np.tanh(np.sum(center(x)*axis,axis=1)/.65)
    check(np.max(np.abs(dv-(raw-raw.mean())[:,None]*axis))<1e-12,(node,'external impulse'))
    d=pdist(x)
    bd=pdist(bx)
    parts=clusters(bd,RC)
    sizes=[len(cluster) for cluster in parts]
    equal(sizes,data['sizes'],(node,'fragment sizes'))
    e=np.array([energy(d,v+dv),energy(bd,bv)])
    check(np.max(np.abs(e-data['ener']))<1e-7,(node,'direct energies'))
    record=dict(tag=node, G=len(node)-1, weight=weight, fragment=fragment)
    record.update(measurements(d, bd, sizes))
    record.update(losses(d,bd,parts))
    check(record['kept']+record['across']+record['within']==record['contacts'],(node,'pair conservation'))
    record.update(invariant_tests(node, x,v,dv,bx,bv,d,bd))
    return record,parts


def summarize(rows):
    by_tag={r['tag']:r for r in rows}
    summary={}
    for generation in range(1,5):
        cohort=[r for r in rows if r['G']==generation]
        total=sum(r['weight'] for r in cohort)
        check(abs(total-1)<1e-12,(generation,'total weight', total))
        avg={key:sum(r[key]*r['weight'] for r in cohort)/total
             for key in ('S130','S','S140','L','C','N','injected_per_atom')}
        summary[generation]=dict(count=len(cohort), mean=avg,
            atoms=sum(r['N'] for r in cohort), below40=sum(r['small'] for r in cohort),
            pieces40=sum(r['n40'] for r in cohort))
        if generation>1:
            D=[r['S']-by_tag[r['tag'][:-1]]['S'] for r in cohort]
            summary[generation].update(up=sum(d>0 for d in D), same=sum(d==0 for d in D),
                                       down=sum(d<0 for d in D), min_delta=min(D), max_delta=max(D))
    leaves=[r['tag'] for r in rows if r['G']==4]
    trends=Counter()
    for tag in leaves:
        vec=[by_tag[tag[:n]]['S'] for n in range(2,6)]
        trends[''.join('+' if b>a else '-' if b<a else '=' for a,b in zip(vec,vec[1:]))]+=1
    bounds={k:max(abs(r[k]) for r in rows) for k in
            ('net_impulse','abs_dP','abs_dL','abs_dCOM','delta_E_per_atom')}
    return dict(nodes=len(rows), growths=len(rows)-8,
                parent_archive_0p_bitwise_xv=True, generations=summary,
                leaf_S_transition_signs=dict(sorted(trends.items())), max_abs=bounds)

def compare_rows(rows):
    # The comparison is optional and can be run after measure.py has written its tables.
    columns=dict(G='g',N='n',weight='weight',S='S',L='L',C='C',S130='S130',S140='S140',
                 largest='top',small='debris',n40='n40',contacts='pairs',kept='retained',
                 across='across',within='within',all_old_neighbors='all_old_neighbors',
                 injected_per_atom='dose')
    with (BASE/'tables'/'main.csv').open(encoding='utf-8',newline='') as f:
        other=list(csv.DictReader(f))
    check(Counter(r['tag'] for r in other)==Counter(r['tag'] for r in rows),'table coverage')
    idx={r['tag']:r for r in other}
    for r in rows:
        for k,v in columns.items():
            check(abs(r[k]-float(idx[r['tag']][v]))<1e-12,(r['tag'],'main.csv',k))
    print('main.csv matched', len(rows), 'nodes x', len(columns), 'quantities')

def main():
    inputs=list(INPUT_IDS)+["1bdb2ed537cd09b2920f7020f9c16e47f152f932cb8c39852b2d5b0317e28df2"]
    names=[f'p{k}m_vac.npz' for k in range(4)]+['p0m_vac-break.npz']
    for name, ident in zip(names,inputs):
        check(sha256((BASE/'input'/name).read_bytes()).hexdigest()==ident,(name,'input digest'))
    paths={p.parent.name:p for p in (BASE/'data').glob('*/run.npz')}
    rows=[]
    def visit(node,weight,parent=None,ix=None):
        check(node in paths,(node,'required node absent'))
        with np.load(paths[node],allow_pickle=False) as f:
            data=dict(f)
        rec,parts=inspect_node(node,data,parent,ix,weight)
        rows.append(rec)
        if len(node)<5:
            eligible=[p for p in parts if len(p)>=40]
            check(eligible,(node,'no surviving daughter'))
            for i,part in enumerate(eligible):
                visit(node+str(i),weight/len(eligible),(data['bx'],data['bv']),part)
    for k in range(4):
        for sign in 'pm':
            visit(str(k)+sign,1/8)
    check(Counter(r['tag'] for r in rows)==Counter(paths.keys()),'unexpected or repeated nodes')
    result=summarize(rows)
    if '--compare' in sys.argv:
        compare_rows(rows)
    with (BASE/'audit.csv').open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    msg=json.dumps(result,ensure_ascii=False,indent=2)
    (BASE/'audit.json').write_text(msg+'\n',encoding='utf-8')
    print(msg)
if __name__=='__main__':
    main()
