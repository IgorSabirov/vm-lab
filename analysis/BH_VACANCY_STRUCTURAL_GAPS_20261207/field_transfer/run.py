"""Frozen parameter scan, controls and saved trajectories. Run in a new directory."""
from pathlib import Path
import csv,gzip,hashlib,json,math,os,platform,sys,time
import numpy as np
from fields import evolve, CUT, PARENT_WEIGHT
OUT=Path('output')
END=80.
SCAN=[(g,mu) for mu in (.4,.55) for g in (4.,7.,10.,14.,20.,28.,40.,55.)]


def write(name,obj):
    (OUT/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')


def measure(q):
    def array(k):
        return np.array([a[k] for a in q['rows']])
    t=array('t');late=t>=END-16
    A=array('wall')
    v=float(np.polyfit(t[late],A[late],1)[0]) if late.sum()>1 and np.all(np.isfinite(A[late])) else None
    width=float(np.median(2/array('slope')[late])/math.sqrt(1-v*v)) if v is not None and abs(v)<1 else None
    E=array('E'); Eb=array('EB')
    return dict(EB_end=float(Eb[-1]),energy_relative_drift=float(max(abs(E/E[0]-1))) if E[0] else None,
                end=float(t[-1]),dt=q['dt'],energy_initial=float(E[0]),energy_final=float(E[-1]),
                max_overlap=float(max(array('overlap'))),source_late=float(max(array('overlap')[t>=CUT])) if max(t)>=CUT else None,
                plateau_error=float(max(abs(array('center_turns')[late]-1))) if late.sum() else None,
                late_min_walls=int(min(array('walls')[late])) if late.sum() else 0,
                late_max_walls=int(max(array('walls')[late])) if late.sum() else 0,
                wall_velocity=v,wall_width_rest=width,last_parent_a=None if math.isnan(array('parent_a')[-1]) else float(array('parent_a')[-1]),
                last_parent_b=None if math.isnan(array('parent_b')[-1]) else float(array('parent_b')[-1]),
                daughter_work=float(np.trapezoid(array('power'),t)),daughter_gain=float(Eb[-1]-Eb[0]))


def main():
    OUT.mkdir()
    t0=time.perf_counter()
    evolve(.16,112.,10.,.4,'full',4)
    cal=time.perf_counter()-t0
    write('forecast.json',dict(calibration_seconds=cal,source=os.getenv('GITHUB_SHA'),matrix=SCAN,
          hardware=platform.machine(),python=sys.version,numpy=np.__version__,expected_seconds=cal*20*95,
          range_seconds=[cal*20*30,cal*20*290],protocol='first qualifying point in declared order; otherwise best plateau match'))
    catalog=[]
    def run(tag,dx,box,g,mu,mode,save=False,cp=None,end=END):
        a=time.perf_counter();q=evolve(dx,box,g,mu,mode,end,save,cp);elapsed=time.perf_counter()-a
        with gzip.open(OUT/(tag+'.csv.gz'),'wt') as f:
            w=csv.DictWriter(f,fieldnames=q['rows'][0]);w.writeheader();w.writerows(q['rows'])
        if mode=='full' and save:
            np.savez_compressed(OUT/(tag+'-cauchy.npz'),x=q['x'],time=CUT,field=q['checkpoint'][0],momentum=q['checkpoint'][1])
        if save and q['profiles']:
            # Store sufficient full-resolution snapshots for energy-scale and autonomous-fork reanalysis.
            ts=list(q['profiles'])
            np.savez_compressed(OUT/(tag+'.npz'),t=ts,x=q['x'],fields=np.array([q['profiles'][t] for t in ts],dtype=np.float32))
        rec=dict(tag=tag,dx=dx,box=box,g=g,mu=mu,mode=mode,elapsed=elapsed,**measure(q))
        catalog.append(rec)
        write('catalog.json',catalog)
        print(tag,rec['EB_end'],rec['plateau_error'],rec['wall_velocity'],flush=True)
        return rec,q
    for g,mu in SCAN:
        run(f'scan-g{g:g}-mu{mu:g}',.16,112,g,mu,'full')
    qualifying=[r for r in catalog if r['late_min_walls']==r['late_max_walls']==2 and
                r['wall_velocity'] is not None and .04<r['wall_velocity']<1 and r['plateau_error']<.35
                and r['source_late']<.01 and r['energy_relative_drift']<.01]
    selected=qualifying[0] if qualifying else min(catalog,key=lambda r:r['plateau_error'])
    g,mu=selected['g'],selected['mu']
    write('selection.json',dict(selected=selected['tag'],qualified=[r['tag'] for r in qualifying],g=g,mu=mu))
    comparisons=[]
    for dx,box in ((.16,112),(.08,112),(.04,112),(.08,144)):
        prefix=f'dx{dx:g}-L{box}'
        full,sol=run(prefix+'-full',dx,box,g,mu,'full',True)
        cut,free=run(prefix+'-fork',dx,box,g,mu,'fork',True,sol['checkpoint'])
        match=[]
        for t,st in free['profiles'].items():
            sf=sol['profiles'][t]
            match.append([t,float(np.max(abs(st[2]-sf[2])))])
        ctrl,one=run(prefix+'-oneway',dx,box,g,mu,'oneway')
        R=sol['rows'];C=one['rows']
        comparisons.append(dict(dx=dx,box=box,fork_max_field_difference=max(v for t,v in match),
                 fork_at_end=match[-1][1],max_parent_shift=max(abs(a['parent_a']-b['parent_a']) for a,b in zip(R,C)),
                 last_parent_shift=R[-1]['parent_a']-C[-1]['parent_a'],
                 parent_separation_at_cut=abs(R[round(CUT*4)]['parent_a']-R[round(CUT*4)]['parent_b']),
                 cutoff_field_comparison=match))
    for mode in ('left','right','zero','recede'):
        run('control-'+mode,.08,112,g,mu,mode)
    write('comparisons.json',comparisons)
    elapsed=sum(r['elapsed'] for r in catalog)
    write('timing.json',dict(integrations=len(catalog),solver_seconds=elapsed,forecast_seconds=cal*20*95,actual_over_forecast=elapsed/(cal*20*95)))
    files=sorted(OUT.glob('*'))
    (OUT/'SHA256SUMS').write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.name}\n' for f in files))


if __name__=='__main__':
    main()
