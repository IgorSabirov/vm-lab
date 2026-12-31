"""Сверка S2 без импорта симулятора или распознавателей. Никаких шагов MD."""
import os
for env in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[env]='1'
import argparse, csv, hashlib
from pathlib import Path
from itertools import product
from functools import lru_cache
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(os.environ.get("S2OUT", Path(__file__).resolve().parent)).resolve()
TAGS = [f'{k}{p}' for k in range(4) for p in 'mp']
RADII = {'S':2.65, 'M':3.025, 'L':3.40}
SETTINGS = ['CS','CM','CL','GS','GM']
GAS = 1450
PHASES = ['pre','cut','r1','r2','r3','r4','final']
if not __debug__:
    raise RuntimeError('Запускайте без -O, проверки assert обязательны.')

def rows(p):
    with open(p, encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))

def ids(v): return list(map(int,v.split()))
def sha(*arrays):
    h = hashlib.sha256()
    for x in arrays: h.update(x.tobytes(order='C'))
    return h.hexdigest()
def same(a,b,tol=1.e-10):
    assert np.max(np.abs(np.asarray(a)-np.asarray(b))) < tol, (a,b)
def vel(x, raw, t):
    # Воспроизведение только условий старта. Порядок операций важен для SHA-256.
    d=x-x.mean(0)
    v=raw-raw.mean(0)
    q=d.T@d
    omega=np.linalg.solve(q.trace()*np.eye(3)-q,np.cross(d,v).sum(0))
    v-=np.cross(omega,d)
    return v*np.sqrt(t*(3*len(x)-3)/(v*v).sum())
@lru_cache(None)
def draws(tag,b,n):
    gen=np.random.Generator(np.random.PCG64([3112907,TAGS.index(tag),b]))
    gen.bit_generator.advance(80000*3)  # 3 независимые равномерные координаты
    return gen.normal(size=(GAS,3)),gen.normal(size=(n,3))

def static(x,v):
    # Скалярная энергия на данном кадре. Без сил, соседских списков MD и интегратора.
    r0=2.3
    i,j=cKDTree(x).query_pairs(r0, output_type='ndarray').T
    r=np.sqrt(np.sum((x[i]-x[j])**2,axis=1))
    u=(1/r)**6
    c=r0**(-6)
    return np.sum(4*(u*(u-1)-c*(c-1))-24*c*(1-2*c)*(r/r0-1))+0.5*np.sum(v**2)

def links(x):
    # Обход графа по координатам только заявленных центров.
    left=set(range(len(x)))
    best=0
    while left:
        todo=[left.pop()]
        size=0
        while todo:
            k=todo.pop()
            size+=1
            near={j for j in left if np.linalg.norm(x[k]-x[j])<=1.35}
            left.difference_update(near)
            todo.extend(near)
        best=max(best,size)
    return best

def inventory():
    a=rows(ROOT/'results'/'geometry.csv')
    g={(v['root'],float(v['R'])):v for v in a}
    assert len(a)==24 and set(g)==set(product(TAGS,RADII.values()))
    for tag in TAGS:
        prev=set()
        ref=g[tag,2.65]
        for R in RADII.values():
            v=g[tag,R]
            ix=ids(v['G1_ids'])
            assert ix==sorted(set(ix)) and len(ix)==int(v['atoms'])
            assert prev < set(ix) and int(v['center']) in ix
            assert v['core']==ref['atoms']
            assert all(v[k]==ref[k] for k in ('center','nx','ny','nz'))
            prev=set(ix)
    a=rows(ROOT/'results'/'input.csv')
    inp={(v['root'],int(v['b']),int(v['j']),v['setting']):v for v in a}
    assert len(a)==480 and set(inp)==set(product(TAGS,[4,5,6],range(4),SETTINGS))
    for tag,b in product(TAGS,[4,5,6]):
        for s in SETTINGS:
            z=[inp[tag,b,j,s] for j in range(4)]
            assert np.ptp([float(v['E0']) for v in z])<1e-9
            assert len({v['gas'] for v in z})==1
            if s[0]=='C': assert z[0]['gas']==inp[tag,b,0,'CL']['gas']
        assert len({inp[tag,b,0,s]['gas'] for s in SETTINGS})==3
    return g,inp

def main(partial):
    geom,inp=inventory()
    todo={f'{s}{h}/{tag}_{b}_{j}':(tag,b,j,s,h) for tag,b,j,s in inp
          for h in ([4,2] if b==4 else [4])}
    files={ext:{p.relative_to(ROOT/'state').with_suffix('').as_posix()
                for p in (ROOT/'state').glob('*/*.'+ext)} for ext in ('csv','npz')}
    assert files['csv']<=todo.keys() and files['npz']<=todo.keys()
    if not partial: assert files['csv']==files['npz']==todo.keys()
    done=files['csv'] & files['npz']
    if not done: raise RuntimeError('Завершённых состояний нет.')
    donor={}; bath={}; energies={}; first={}; report={}; dtwins=events=connected=0
    for name in sorted(done):
        tag,b,j,s,h=todo[name]
        r=inp[tag,b,j,s]
        R=RADII[s[1]]
        m=int(r['m'])
        g=geom[tag,R]
        rin=4.90 if s[0]=='C' else R+1.50
        same([float(r[k]) for k in ('R','rin','gap','m')],[R,rin,rin-R,int(g['atoms'])])
        base=ROOT/'state'/name
        line=rows(base.with_suffix('.csv'))
        assert [v['phase'] for v in line]==PHASES, name
        with np.load(base.with_suffix('.npz'),allow_pickle=False) as f:
            x,v,F,U,t,p=[f[k] for k in ('x','v','F','U','th','post')]
        assert x.shape==(11,GAS+m,3) and v.shape==x.shape[1:]
        assert F.shape==(6,GAS,3) and U.shape==F.shape[1:]
        assert t.shape==(250,7) and p.shape==(25,7)
        assert all(np.isfinite(q).all() for q in (x,v,F,U,t,p)),name
        assert np.array_equal(x[-1,m:],F[0]),name
        for trace in (t,p):
            assert np.array_equal(trace[:,0],np.arange(1,len(trace)+1))
            assert np.array_equal(trace[1:,4],trace[:-1,6])
        assert (t[:225,3]==.215).all() and (t[225:,3]==.055).all()
        assert (p[:,1]==1.).all() and np.array_equal(p[:,5],p[:,6])
        same(t[:,1]**2,1.+np.where(t[:,0]<=225,.62,.60)*(t[:,3]/t[:,2]-1.))
        x0=x[0]
        d=x0[:m]; z=x0[m:]
        assert np.array_equal(d,donor.setdefault((tag,R,j),d.copy()))
        assert np.array_equal(z,bath.setdefault((tag,b,rin),z.copy()))
        assert np.linalg.norm(z,axis=1).min()>rin
        sep=cKDTree(d).query(z)[0].min()
        assert sep>1.35
        same(sep,float(r['sep']))
        large=ids(geom[tag,3.40]['G1_ids'])
        raw,seed=draws(tag,b,len(large))
        keep=np.searchsorted(large,ids(g['G1_ids']))
        pe=np.array([float(inp[tag,b,k,s]['PE']) for k in range(4)])
        temp=.055+2*(pe.mean()-pe[j])/(3*m-3)
        w=vel(d,seed[keep],temp)
        u=vel(z,raw,.25)
        assert sha(z,u)==r['gas'] and sha(x0,np.vstack([w,u]))==r['init'],name
        same(.5*np.sum(w*w),float(r['Kdon']))
        same(pe[j]+.5*np.sum(w*w)+.5*np.sum(u*u),float(r['E0']))
        first.setdefault((tag,b,j,s),set()).add((h,sha(x0)))
        energies.setdefault((tag,b,s,h),[]).append(t[0,4])
        drift=np.max(np.abs(p[:,5]-p[0,4]))/GAS
        err=max(abs(static(x0,np.vstack([w,u]))-t[0,4]),
                abs(static(x[-1],v)-t[-1,6]), abs(static(F[0],v[m:])-p[0,4]),
                abs(static(F[-1],U)-p[-1,6]))
        assert err<1.e-7 and abs(t[0,4]-float(r['E0']))<1.e-7,(name,err)
        count,dr,er=report.get(h,(0,0.,0.))
        report[h]=(count+1,max(drift,dr),max(err,er))
        for l,y in zip(line,[x[-1],*F]):
            assert (l['root'],int(l['b']),int(l['j']),float(l['dt']))==(tag,b,j,h/1000)
            assert sha(y)==l['hash'],name
            same(float(l['E0']),t[0,4])
            same(float(l['Kseed']),float(r['Kdon']))
            same(float(l['drift']),drift,1.e-15)
            a=ids(l['pids'])
            assert a==sorted(set(a)) and all(0<=i<GAS for i in a)
            assert int(l['Y'])==len(a) and int(l['event'])==int(len(a)>=3)
            assert int(l['links'])==links(y[-GAS:][a]),name
            assert int(l['Y8'])<=len(a)<=int(l['Y16']) and int(l['thin'])<=len(a)<=int(l['broad'])
            if l['phase']=='pre':
                dist=np.array([np.linalg.norm(y[:m]-y[m+i],axis=1).min() for i in a])
                far=[i for i,di in zip(a,dist) if di>2.3]
                assert far==ids(l['farids']) and len(far)==int(l['far'])
                assert int(l['fresh'])==int(sum(dist>1.4))
            if l['phase']=='final':
                events+=int(len(a)>=3)
                connected+=int(int(l['links'])>=3)
    for pair in first.values():
        assert len({z for h,z in pair})==1
        dtwins+=int(len(pair)==2)
    spread=max(np.ptp(v) for v in energies.values())
    assert spread<1e-8
    for (tag,R,j),d in donor.items():
        g=geom[tag,R]
        ix=ids(g['G1_ids'])
        c=ix.index(int(g['center']))
        if j==0:
            assert np.linalg.norm(d-d[c],axis=1).max()<R
        if (tag,3.40,j) in donor:
            full=donor[tag,3.40,j]
            idsL=ids(geom[tag,3.40]['G1_ids'])
            assert np.array_equal(d,full[np.searchsorted(idsL,ix)])
            if j==0:
                mask=np.linalg.norm(full-full[idsL.index(int(g['center']))],axis=1)<R
                assert np.array_equal(np.array(idsL)[mask],ix)
        if (tag,R,0) in donor:
            a=donor[tag,R,0]
            n=np.array([float(g[k]) for k in ('nx','ny','nz')])
            same(np.linalg.norm(n),1.)
            z=(a-a[c])@n
            rot=((z>.45)&bool(j&1))|((z<-.45)&bool(j&2))
            same(d,np.where(rot[:,None],2*(a@n)[:,None]*n-a,a))
    if not partial:
        assert len(donor)==96 and len(bath)==72 and dtwins==160
        assert len(energies)==160 and all(len(v)==4 for v in energies.values())
    print('PARTIAL' if partial else 'OK',f'raw={len(done)}/640 frames={len(done)*7} dt_pairs={dtwins} baths={len(bath)}')
    print(f'E0_max_quartet_spread={spread:.4g} final_Y>=3={events} links>=3={connected}')
    for h,(n,dr,er) in sorted(report.items()):
        print(f'dt={h/1000:.3f} n={n} max_post_drift_per_atom={dr:.8g} max_abs_static_energy_error={er:.6g}')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--partial',action='store_true',help='Проверить только записанные траектории.')
    main(ap.parse_args().partial)
