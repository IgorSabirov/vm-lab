"""Offline check of every complete refit forward evaluation, without invoking CLASS.

Set PLANCK, ACT and LOWE as in the fit. Run
  python src/direct.py OUT NEW_CSV
Optional --limit N selects the first N completed runs for a smoke test only.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sys

for env in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS',
            'NUMEXPR_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[env] = '1'
sys.dont_write_bytecode = True
for env in ('PLANCK', 'ACT'):
    sys.path.insert(1, os.environ[env])

import numpy as np
from numpy.polynomial import Chebyshev
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize_scalar
from model import Experiment, NEFF

ROOT = Path(__file__).resolve().parents[1]
ATOL = 1.e-7
YLO, YHI = 0.5, 1.5
NODES, WEIGHTS = np.polynomial.legendre.leggauss(64)


def check(truth, what):
    if not truth:
        raise ValueError(what)


def desi(params, rd):
    """Flat massless cosmology, fiducial density convention of #266.
    Gauss-Legendre integral in scale factor, against model.bao's quad in z.
    """
    a0 = 1 / (1 + 2.33)
    wm = params['omega_b'] + params['omega_cdm']
    wr = 2.47297533e-5 * (1 + 0.227107317660239 * params['N_ur'])
    wl = (params['H0']/100)**2 - wm - wr

    def integrand(a):
        return (2997.92458 / rd) / np.sqrt(wr + a*wm + wl*a**4)

    half = (1-a0)/2
    dm = half * (WEIGHTS @ integrand((1+a0)/2 + half*NODES))
    dh = integrand(a0) * a0**2
    u, v, rho = (dm-38.99)/.53, (dh-8.632)/.101, -.431
    chi = (u*u - 2*rho*u*v + v*v) / (1-rho**2)
    return (float(dm), float(dh)), float(chi)


def profile_direct(act, tt, te, ee):
    """ACT's theory vector is quadratic in yp2 (TT, TE*y, EE*y^2).
    Recover its quartic chi2 from five direct likelihood evaluations.
    Test both boundaries and every real stationary point with the public API.
    """
    def chi(y):
        return -2*float(act.loglike(tt, te, ee, float(y)))

    ys = 1 + .5*np.cos(np.arange(5)*np.pi/4)
    values = [chi(y) for y in ys]
    q = Chebyshev.fit(ys, values, 4, domain=[YLO, YHI])
    candidates = [YLO, YHI] + [float(z.real) for z in q.deriv().roots()
                              if abs(z.imag) < 1.e-10 and YLO < z.real < YHI]
    best, y = min((chi(t), t) for t in candidates)
    return y, best, abs(best - float(q(y)))


def profile_bins(exp, vec):
    # Independent bounded scalar search on the precomputed ACT bins.
    def chi(y):
        theory = vec[exp.np:exp.np+exp.na] * y**exp.powers
        r = exp.facs[1] @ (exp.a.X_data-theory)
        return float(r@r)

    sol = minimize_scalar(chi, bounds=(YLO, YHI), method='bounded',
                          options={'xatol': 1.e-12})
    check(sol.success, 'ACT scalar search failed')
    return min((chi(t), t) for t in (YLO, float(sol.x), YHI))[1]


def source(d, exp):
    doc = json.loads((d/'done.json').read_text())
    p = doc['params']
    key = hashlib.sha256(json.dumps(p, sort_keys=True).encode()).hexdigest()[:20]
    check(doc['exit']==0 and d.name==doc['key']==key, 'run metadata or parameter key mismatch')
    ini = dict(tuple(x.strip() for x in s.split('=',1))
               for s in (d/'class.ini').read_text().splitlines() if '=' in s)
    check(all(ini.get(k)==str(v) for k,v in p.items()), 'CLASS input differs from done.json')
    check(p['N_ur']==NEFF[doc['case']] and p['N_ncdm']==0 and p['format']=='camb',
          'radiation or spectrum convention')
    yp = float(exp.bbn[doc['case']](p['omega_b']))
    he = yp * 4.0026032541/4
    check(abs(yp-doc['Yp'])<1.e-12 and abs(p['YHe']-he/(he+1.00782503223*(1-yp)))<1.e-12,
          'BBN or helium mass fraction')
    match = re.search(r'comoving sound horizon rs = ([\d.]+) Mpc', (d/'stdout.log').read_text())
    check(match and float(match[1])==doc['rd_Mpc'], 'drag scale mismatch')
    files = [f for f in d.glob('cl_*cl_lensed.dat*') if f.name.endswith(('.dat', '.dat.gz'))]
    check(len(files)==1, 'expected exactly one lensed spectrum')
    data = files[0].read_bytes()
    if files[0].suffix=='.gz':
        data = gzip.decompress(data)
    check(hashlib.sha256(data).hexdigest()==doc['lensed_sha256'], 'spectrum SHA-256 mismatch')
    header = next(s for s in data.splitlines() if b'2:TT' in s)
    check(b'3:EE' in header and b'5:TE' in header, 'unexpected spectrum column order')
    spec = np.loadtxt(io.BytesIO(data), usecols=(0,1,2,4))
    check(np.array_equal(spec[:,0], np.arange(2,8201)) and np.isfinite(spec).all(),
          'multipole or finite-value test')
    vec = np.load(d/'bins.npy', allow_pickle=False)
    check(vec.shape==(905,) and np.isfinite(vec).all(), 'invalid vector')
    return doc, spec, vec


def point(d, exp, low):
    doc, spec, vec = source(d,exp)
    _, tt, ee, te = spec.T
    ratios, bao_chi = desi(doc['params'], doc['rd_Mpc'])
    vec_err = float(np.max(np.abs(exp.project(spec, ratios)-vec)))
    pl = -2*float(exp.p.loglike(tt, te, ee, ellmin=2))
    y, act, quartic_err = profile_direct(exp.a, tt, te, ee)
    y_model = profile_bins(exp, vec)
    q = ee[:28]
    check(np.all((q>=0) & (q<=exp.grid[-1])), 'SimAll point outside table')
    # Separate one-dimensional calls and integer bin selection, in D_ell [microK^2].
    smooth = 2*sum(float(maximum-f(v)) for (maximum, f),v in zip(low,q))
    stepped = 2*sum(float(maximum-exp.low[int(v*1.e4),j])
                    for j,((maximum,_),v) in enumerate(zip(low,q)))
    direct = dict(Planck=pl, ACT=act, DESI=bao_chi, lowE=smooth, step=stepped)
    model = exp.values(vec,y_model,'smooth')
    model['step'] = exp.values(vec,y_model,'step')['lowE']
    model_at_y = exp.values(vec,y,'smooth')['ACT']
    for costs in (direct,model):
        costs['noee'] = costs['Planck'] + costs['ACT'] + costs['DESI']
        costs['lowee'] = costs['noee'] + costs['lowE']
        costs['lowee_step'] = costs['noee'] + costs['step']
    diffs = {'err_'+k:abs(direct[k]-model[k]) for k in direct}
    diffs.update(err_act_at_same_y=abs(act-model_at_y), err_act_quartic=quartic_err)
    check(np.isfinite(list(diffs.values())+[vec_err,y,y_model]).all(), 'nonfinite check')
    err = max(diffs.values())
    return dict(key=d.name,case=doc['case'],grid=doc['grid'],rd_Mpc=doc['rd_Mpc'],
                DM_over_rd=ratios[0],DH_over_rd=ratios[1],yp2=y,yp2_model=y_model,
                abs_yp2_difference=abs(y-y_model), **direct,
                **{'model_'+k:v for k,v in model.items()}, **diffs,
                max_abs_bin_error=vec_err,max_abs_chi2_error=err,
                passed=(err<=ATOL and vec_err<=ATOL))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out', type=Path)
    ap.add_argument('check_csv', type=Path)
    ap.add_argument('--limit', type=int)
    args = ap.parse_args()
    dirs = sorted(d for d in (args.out/'runs').iterdir() if d.is_dir())
    if args.limit is not None:
        check(args.limit>0, 'positive test limit required')
        dirs = [d for d in dirs if (d/'done.json').is_file()][:args.limit]
    check(dirs, 'no completed spectra')
    check(not args.check_csv.exists(), 'output already exists')
    exp = Experiment(Path(os.environ['PLANCK'])/'data', ROOT/'data/bbn.csv',
                     Path(os.environ['LOWE']))
    low = [(max(column), PchipInterpolator(exp.grid, column, extrapolate=False))
           for column in exp.low.T]
    rows = []
    failures = []
    for d in dirs:
        try:
            row = point(d, exp, low)
            rows.append(row)
            if not row['passed']:
                failures.append(d.name+' outside tolerance')
        except Exception as exc:
            failures.append(d.name+' '+repr(exc))
    if rows:
        with args.check_csv.open('x', newline='') as f:
            w = csv.DictWriter(f, fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
    print(json.dumps(dict(requested=len(dirs),tested=len(rows),failures=failures,
            smoke_test=args.limit is not None,tolerance=ATOL,
            **{field:max((r[field] for r in rows), default=None)
               for field in ('max_abs_chi2_error','max_abs_bin_error','abs_yp2_difference')}),
            indent=2))
    if failures:
        raise SystemExit(1)


if __name__=='__main__':
    main()
