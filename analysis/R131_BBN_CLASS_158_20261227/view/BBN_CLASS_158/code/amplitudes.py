"""Supplementary test: full spectra at fixed angle for variable input energies.
Recompute a common control once, then evaluate each pair using #266 scripts.
"""
import subprocess as sp, datetime as dt, json, os, sys, csv, time, shutil, hashlib
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parents[1]
src,cl,planck,out=map(lambda s:Path(s).resolve(),sys.argv[1:])
out.mkdir()
fixed=root/'likelihood/fixed_orig'
status=[]
def run(script,*args):
    cmd=[sys.executable,str(script),*map(str,args)]
    stamp=dt.datetime.now(dt.timezone.utc).isoformat()
    start=time.monotonic()
    p=sp.run(cmd)
    status.append(dict(start=stamp,seconds=time.monotonic()-start,cmd=cmd,exit=p.returncode))
    (out/'calls.json').write_text(json.dumps(status,indent=2))
    p.check_returncode()
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def write(p,rows):
    with p.open('x') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
data=read(src/'scale.csv')
rep=[]
for label,fa,fb in [('half',.5,.5),('unit',1.,1.),('equal',1.,.95)]:
    d=out/label;d.mkdir()
    inp=[]
    for case,tag,F in [('control_control','A',0.),('pulse_A','A',fa),('pulse_B','B',fb)]:
        q=next(r for r in data if r['case']==tag and float(r['F'])==F)
        inp.append(dict(case=case,F=F,R=q['R'],N_eff=q['N_eff'],LINX_Yp=q['LINX_Yp']))
    write(d/'input.csv',inp)
    new=[]
    for rr in inp:
        case=rr['case']
        copy='half' if case=='control_control' and label!='half' else 'unit' if case=='pulse_A' and label=='equal' else None
        if copy:
            assert rr==next({k:float(v) if k=='F' else v for k,v in t.items()} for t in read(out/copy/'input.csv') if t['case']==case)
            for path in (out/copy).glob(case+'*'):shutil.copy(path,d/path.name)
        else:new.append(rr)
    write(d/'to_run.csv',new)
    run(root/'inputs/cmb_fixed/spectra.py',cl,d/'to_run.csv',d,'--theta100','1.040301')
    run(fixed/'compare.py',cl,d/'input.csv',d/'projection.csv')
    run(fixed/'act_dr4.py',d,d/'act.csv')
    run(fixed/'joint.py',d,d/'act.csv',d/'projection.csv',planck/'data',cl,d/'joint.csv')
    for row,raw in zip(read(d/'joint.csv'),inp,strict=True):
        assert row['case']==raw['case']
        spec=next(d.glob(row['case']+'*cl_lensed.dat'))
        assert np.array_equal(np.loadtxt(spec,usecols=0),np.arange(2,8201))
        rep.append(dict(test=label,**raw,sha256=hashlib.sha256(spec.read_bytes()).hexdigest(),**{k:v for k,v in row.items() if k!='case'}))
write(out/'amplitudes.csv',rep)
p,q=[np.loadtxt(next((out/'equal').glob('pulse_'+s+'*cl_lensed.dat'))) for s in ['A','B']]
err=np.max(abs(p-q),axis=0)
(out/'equal.json').write_text(json.dumps(dict(shape=p.shape,max_abs_by_col=err.tolist(),delta_chi2_BA=float(rep[-1]['delta_chi2_CMB_Lya'])-float(rep[-2]['delta_chi2_CMB_Lya'])),indent=2))
assert np.array_equal(p,q) and rep[-1]['delta_chi2_CMB_Lya']==rep[-2]['delta_chi2_CMB_Lya']
