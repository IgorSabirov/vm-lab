"""Evaluate likelihood at externally supplied fixed CLASS parameter points. No optimization."""
import argparse
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import re
import numpy as np
from scipy.interpolate import PchipInterpolator
from model import CASES, Experiment, bao

ROOT=Path(__file__).resolve().parent
EXPECTED=set(itertools.product(CASES, ('noee','lowee'), ('archive','fine')))
INTERNAL=1e-8
REPLAY=0.01

def read_inputs(path):
    cl=path/'cl_lensed.dat'
    if not cl.exists() and cl.with_suffix('.dat.gz').is_file():
        cl=cl.with_suffix('.dat.gz')
    x=np.loadtxt(cl,usecols=(0,1,2,4)) # ell, TT, EE, TE in D_ell [microK^2]
    if not (x.shape[0]>=4999 and np.all(x[:,0]==np.arange(2,len(x)+2)) and np.isfinite(x).all()):
        raise ValueError(f'Invalid multipole grid: {cl}')
    log=(path/'stdout.log').read_text()
    rd=float(re.search(r'comoving sound horizon rs = ([\d.]+) Mpc',log)[1])
    return x,rd,hashlib.sha256(cl.read_bytes()).hexdigest()

def direct(exp,D,pol,ratios,include):
    _,tt,ee,te=D.T
    # Public method of each likelihood, independent binning and contraction.
    result={'Planck':float(-2*exp.p.loglike(tt,te,ee,ellmin=2)),
            'ACT':float(-2*exp.a.loglike(tt,te,ee,pol))}
    u,v=(ratios[0]-38.99)/.53,(ratios[1]-8.632)/.101
    rho=-.431
    result['DESI']=(u*u+v*v-2*rho*u*v)/(1-rho*rho)
    # Independent evaluation of the same SimAll PCHIP with 28 one-dimensional splines.
    terms=[]
    if include:
        for series,q in zip(exp.low.T,ee[:28]):
            if q<0 or q>exp.grid[-1]: raise ValueError(f'EE outside SimAll support: {q}')
            terms.append(2*(np.max(series)-PchipInterpolator(exp.grid,series)(q)))
    result['lowE']=float(sum(terms))
    return result

def write(path,rows):
    with path.open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]))
        out.writeheader()
        out.writerows(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('runs',type=Path)
    p.add_argument('profile',type=Path)
    p.add_argument('out',type=Path)
    p.add_argument('--subset',action='store_true',help='Evaluate existing triplets from a partial replay.')
    p.add_argument('--comparison-only',action='store_true',help='Non-identical inputs. Keep archive discrepancies as diagnostics.')
    p.add_argument('--finer',action='store_true',help='Evaluate *_finer at the 6 PR266 fine parameter locations.')
    a=p.parse_args()
    if a.finer: a.comparison_only=True
    expected={item for item in EXPECTED if not a.finer or item[2]=='fine'}
    a.out.mkdir(parents=True,exist_ok=True)
    with a.profile.open(newline='') as f: rows=list(csv.DictReader(f))
    e=Experiment(Path(os.environ['PLANCK'])/'data',Path(os.environ['BBN']),Path(os.environ['LOWE']))
    vectors={}; costs={}; keys={}; check=[]
    stored=np.load(ROOT/'orig/results/best_observables.npz',allow_pickle=False)
    for row in rows:
        case,mode,grid=row['case'],('lowee' if row['data'].endswith('+SimAll_EE') else 'noee'),row['CLASS_grid']
        key='_'.join((case,mode,grid))
        if a.finer and grid!='fine': continue
        run_key=key+'r' if a.finer else key
        if key in keys: raise ValueError('Duplicate '+key)
        if a.subset and not list((a.runs/run_key).glob('cl_lensed.dat*')): continue
        keys[key]=(case,mode,grid)
        s,rd,sha=read_inputs(a.runs/run_key)
        pol=float(row['yp2'])
        ratios=bao(2.33,*[float(row[k]) for k in ('H0','omega_b','omega_c','Neff')],rd)
        vec=e.project(s,ratios)
        vectors[run_key]=vec
        smooth='smooth' if mode=='lowee' else None
        c=e.values(vec,pol,smooth)
        independent=direct(e,s,pol,ratios,smooth)
        diff={k:abs(c[k]-independent[k]) for k in c}
        cost=sum(c.values())
        delta=vec-stored[key]
        low_step=e.values(vec,pol,'step')['lowE'] if smooth else 0.
        costs[key]={'key':run_key,'reference_key':key, 'case':case,'mode':mode,'grid':('finer' if a.finer else grid),
            'ell_max':int(s[-1,0]),'rd_Mpc':rd,'DM_over_rd':ratios[0],'DH_over_rd':ratios[1],
            'yp2':pol, **c, 'sum':cost,'lowE_step':low_step,
            'sum_step':cost-c['lowE']+low_step,'archive_sum':float(row['sum']),
            'sum_error':cost-float(row['sum']),'archive_delta_chi2':float(row['delta_chi2']),
            'archive_delta_chi2_step':float(row['delta_chi2_lowE_step']),
            'max_abs_vector_difference':float(np.max(np.abs(delta))),
            'max_abs_loglike_difference':max(diff.values()),'spectrum_sha256':sha}
        ref=json.loads((ROOT/'orig/results/best'/(key+'.json')).read_text())['components']
        for name,val in c.items():
            check.append({'key':run_key,'component':name,'PR266':ref[name],'projection':val,'direct':independent[name],
                        'abs_archive_error':abs(ref[name]-val),'abs_direct_error':diff[name],
                        'pass_direct':diff[name]<=INTERNAL})
    if not costs or (not a.subset and set(keys.values())!=expected): raise ValueError('Incomplete set')
    for key,r in costs.items():
        base=costs['_'.join(('control_control',r['mode'],keys[key][2]))]
        for name in ('Planck','ACT','DESI','lowE'):
            r['delta_'+name]=r[name]-base[name]
        r['delta_chi2']=r['sum']-base['sum']
        r['delta_chi2_step']=r['sum_step']-base['sum_step']
        r['delta_error']=r['delta_chi2']-r['archive_delta_chi2']
        r['delta_step_error']=r['delta_chi2_step']-r['archive_delta_chi2_step']
        r['pass_replay']=max(abs(r['sum_error']),abs(r['delta_error']))<=REPLAY
        print(f"{r['key']:31s} chi2={r['sum']:.10f} dchi2={r['delta_chi2']:+.10f} error={r['delta_error']:+.3g}")
    write(a.out/'likelihood.csv', list(costs.values()))
    write(a.out/'components.csv',check)
    np.savez_compressed(a.out/'observables.npz',**vectors)
    maxabs=lambda name:max(abs(r[name]) for r in costs.values())
    summary=dict(n=len(costs),complete=set(keys.values())==expected,
                 archive_threshold=REPLAY,internal_threshold=INTERNAL,
                 max_abs_chi2_error=maxabs('sum_error'),max_abs_delta_error=maxabs('delta_error'),
                 max_abs_delta_error_step=maxabs('delta_step_error'),
                 max_abs_direct_error=maxabs('max_abs_loglike_difference'),
                 max_abs_vector_element_error=maxabs('max_abs_vector_difference'),
                 pass_projection=all(r['pass_direct'] for r in check),
                 pass_replay=all(r['pass_replay'] for r in costs.values()),
                 comparison_only=a.comparison_only)
    print(json.dumps(summary,indent=2))
    (a.out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    if not summary['pass_projection'] or (not a.comparison_only and not summary['pass_replay']):
        raise SystemExit(1)
if __name__=='__main__': main()
