"""Low-l CLASS geometry control. Two pulse strengths and equal energies."""
import csv,os,sys,re,subprocess,json,datetime,time
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
src,exe,out=map(lambda v:Path(v).resolve(),sys.argv[1:])
out.mkdir(parents=True)
pick=[r for r in csv.DictReader((src/'scale.csv').open()) if float(r['F'])!=0 or r['case']=='A']
assert len(pick)==6
def geometry(r):
    letter=r['case']
    F=float(r['F'])
    tag=letter+str(round(F*100))
    y=float(r['LINX_Yp'])
    q=4.0026032541*y/4
    params={'100*theta_s':1.040301,'omega_b':.02242,'omega_cdm':.12,'N_ur':r['N_eff'],'N_ncdm':0,
            'YHe':q/(q+1.00782503223*(1-y)),'T_cmb':2.7255,'tau_reio':.054,'n_s':.965,'A_s':2.1e-9,
            'output':'tCl','l_max_scalars':30,'input_verbose':1,'thermodynamics_verbose':1,
            'root':str(out/(tag+'_')),'write background':'yes'}
    ini=out/(tag+'.ini')
    ini.write_text(''.join(f'{k} = {v}\n' for k,v in params.items()))
    stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
    tic=time.monotonic()
    p=subprocess.run([exe,ini],cwd=exe.parent,capture_output=True,text=True,env={**os.environ,'OMP_NUM_THREADS':'1'})
    (out/(tag+'.log')).write_text(p.stdout+p.stderr)
    (out/(tag+'.json')).write_text(json.dumps(dict(start=stamp,seconds=time.monotonic()-tic,exit=p.returncode,args=[str(k) for k in p.args])))
    p.check_returncode()
    h0=100*float(re.search(r"found 'h = ([0-9.e+\-]+)'",p.stdout)[1])
    rd=float(re.search(r'comoving sound horizon rs = ([\d.]+) Mpc',p.stdout)[1])
    path=next(out.glob(tag+'_*background.dat'))
    header=next(line for line in path.read_text().splitlines() if 'comov. dist.' in line)
    cols={name.strip():int(i)-1 for i,name in re.findall(r'(\d+):(.+?)(?=\s+\d+:|$)',header)}
    def col(s):return next(i for name,i in cols.items() if name.startswith(s))
    z,h,dc=np.loadtxt(path,usecols=[col('z'),col('H ['),col('comov. dist.')],unpack=True)
    DM=float(PchipInterpolator(z[::-1],dc[::-1])(2.33))/rd
    DH=1/float(PchipInterpolator(z[::-1],h[::-1])(2.33))/rd
    path.unlink()
    u=(DM-38.99)/.53;v=(DH-8.632)/.101;rho=-.431
    return dict(case=letter,F=F,R=r['R'],N_eff=r['N_eff'],Yp=y,D_H=r['LINX_D_H'],H0=h0,rd_Mpc=rd,DM_over_rd=DM,DH_over_rd=DH,chi2_Lya=(u*u+v*v-2*rho*u*v)/(1-rho*rho))
with (out/'geometry.csv').open('w') as f:
    results=[]
    for row in sorted(pick,key=lambda r:float(r['R'])):
        res=geometry(row);results.append(res)
        if len(results)==1:
            writer=csv.DictWriter(f,fieldnames=list(res));writer.writeheader()
        print(res,flush=True)
        writer.writerow(res);f.flush()
a=next(r for r in results if r['case']=='A' and r['F']==1)
b=next(r for r in results if r['case']=='B' and r['F']==.95)
diff={k:float(a[k])-float(b[k]) for k in a if k not in ('case','F')}
(out/'matched.json').write_text(json.dumps(diff,indent=2)+'\n')
assert max(map(abs,diff.values()))<1e-9,diff
