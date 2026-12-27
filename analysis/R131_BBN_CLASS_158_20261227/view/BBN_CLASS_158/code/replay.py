"""Fresh CLASS solves from a CSV of parameter locations. No cached spectra."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,os,subprocess,csv,time,json,datetime
import numpy as np
ap=argparse.ArgumentParser()
ap.add_argument('binary',type=Path)
ap.add_argument('csv',type=Path)
ap.add_argument('out',type=Path)
ap.add_argument('--workers',type=int,default=2)
ap.add_argument('--grid',choices=['archive','fine','finer'])
ap.add_argument('--threads',type=int,default=1)
a=ap.parse_args()
exe=a.binary.resolve()
def go(row):
    grid=a.grid or row['CLASS_grid']
    mode='lowee' if 'SimAll' in row['data'] else 'noee'
    name='_'.join([row['case'],mode,grid])
    out=(a.out/name).resolve()
    out.mkdir(parents=True)
    Y=float(row['Yp'])
    h4=4.0026032541/4*Y
    params=dict(H0=row['H0'],omega_b=row['omega_b'],omega_cdm=row['omega_c'],N_ur=row['Neff'],N_ncdm=0,
                YHe=h4/(h4+1.00782503223*(1-Y)),T_cmb=2.7255,tau_reio=row['tau'],n_s=row['n_s'],
                A_s=np.exp(float(row['ln_1e10_As']))*1e-10,output='tCl,pCl,lCl',lensing='yes',
                l_max_scalars=8200,format='camb',headers='yes',thermodynamics_verbose=1)
    if grid=='fine': params.update(l_logstep=1.06,l_linstep=25,k_per_decade_for_pk=20)
    elif grid=='finer': params.update(l_logstep=1.04,l_linstep=16,k_per_decade_for_pk=28)
    params['root']=str(out/'fit_')
    ini=out/'cosmo.ini'
    ini.write_text(''.join(f'{k} = {v}\n' for k,v in params.items()))
    start=time.monotonic()
    iso=datetime.datetime.now(datetime.timezone.utc).isoformat()
    with (out/'stdout.log').open('w') as log:
        res=subprocess.run([exe,ini],cwd=exe.parent,env={**os.environ,'OMP_NUM_THREADS':str(a.threads)},stdout=log,stderr=subprocess.STDOUT)
    detail=dict(start=iso,seconds=time.monotonic()-start,exit=res.returncode,command=res.args,threads=a.threads)
    (out/'run.json').write_text(json.dumps(detail,default=str))
    res.check_returncode()
    next(out.glob('fit_*cl_lensed.dat')).rename(out/'cl_lensed.dat')
    for f in out.glob('fit_*cl.dat'): f.unlink()
    print(name,round(detail['seconds'],2),flush=True)
with a.csv.open() as fp: rows=list(csv.DictReader(fp))
with ThreadPoolExecutor(a.workers) as pool:list(pool.map(go,rows))
