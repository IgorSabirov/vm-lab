import os,sys,hashlib,json,time,subprocess,datetime,re,csv,threading,resource
from pathlib import Path
import numpy as np
from model import Experiment,CENTER,SCALE,NEFF,CASES,bao
from concurrent.futures import ThreadPoolExecutor
base=Path(__file__).resolve().parents[1]
PL=json.loads((base/'plan.json').read_text())
out=Path(os.environ['FIT_OUT']).resolve()
exe=Path(os.environ['CLASS']).resolve()
E=Experiment(Path(os.environ['PLANCK'])/'data',base/'data/bbn.csv',Path(os.environ['LOWE']))
assert {r['case']:float(r['N_eff']) for r in csv.DictReader((base/'data/bbn_input.csv').open())}==NEFF
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def log(*args):print(stamp()[11:19],*args,flush=True)
def start(c):return (np.array(PL['start'][c])-CENTER)/SCALE
def keys(c,x,grid='fine'):
    wb,wc,h0,ns,amp,tau=CENTER+SCALE*np.asarray(x)
    yp=float(E.bbn[c](wb)); assert np.isfinite(yp)
    he=4.0026032541/4*yp
    params=dict(H0=h0,omega_b=wb,omega_cdm=wc,N_ur=NEFF[c],N_ncdm=0,
       YHe=he/(he+1.00782503223*(1-yp)),T_cmb=2.7255,tau_reio=tau,n_s=ns,A_s=np.exp(amp+2*tau)*1e-10,
       output='tCl,pCl,lCl',lensing='yes',l_max_scalars=8200,format='camb',headers='yes',thermodynamics_verbose=1)
    if grid=='fine':params.update(l_logstep=1.06,l_linstep=25,k_per_decade_for_pk=20)
    elif grid=='finer':params.update(l_logstep=1.04,l_linstep=16,k_per_decade_for_pk=28)
    else:assert grid=='archive'
    key=hashlib.sha256(json.dumps(params,sort_keys=True).encode()).hexdigest()[:20]
    return params,yp,key
def solve(c,x,grid='fine'):
    params,yp,key=keys(c,x,grid)
    d=out/'runs'/key
    vpath=d/'bins.npy'
    if (d/'done.json').exists():return np.load(vpath)
    d.mkdir(exist_ok=True,parents=True)
    ini=d/'class.ini'
    st=stamp()
    ini.write_text(''.join(f'{k} = {v}\n' for k,v in params.items())+'root = '+str(d/'cl_')+'\n')
    t=time.monotonic()
    with (d/'stdout.log').open('w') as lf:
        p=subprocess.Popen([exe,ini],cwd=exe.parent,stdout=lf,stderr=subprocess.STDOUT,env={**os.environ,'OMP_NUM_THREADS':'1'})
        pid,status,res=os.wait4(p.pid,0)
        p.returncode=os.waitstatus_to_exitcode(status)
    dt=time.monotonic()-t
    doc=dict(key=key,case=c,grid=grid,start=st,stop=stamp(),seconds=dt,cpu=res.ru_utime+res.ru_stime,peak_kb=res.ru_maxrss,
       exit=p.returncode,x=list(x),Yp=yp,params=params)
    if p.returncode:
        (d/('fail%d.json'%time.time_ns())).write_text(json.dumps(doc))
        raise RuntimeError((p.returncode,str(d),(d/'stdout.log').read_text()[-500:]))
    rd=float(re.search(r'comoving sound horizon rs = ([\d.]+) Mpc',(d/'stdout.log').read_text())[1])
    sp=next(d.glob('cl_*cl_lensed.dat'))
    dat=np.loadtxt(sp,usecols=(0,1,2,4));assert np.array_equal(dat[:,0],np.arange(2,8201))
    v=E.project(dat,bao(2.33,params['H0'],params['omega_b'],params['omega_cdm'],NEFF[c],rd))
    assert len(v)==905 and np.all(np.isfinite(v))
    doc.update(rd_Mpc=rd,lensed_sha256=hashlib.sha256(sp.read_bytes()).hexdigest())
    np.save(vpath,v)
    (d/'done.json').write_text(json.dumps(doc,indent=2))
    log(c,grid,key,'wall %.2f cpu %.2f peak MB %.0f'%(dt,doc['cpu'],doc['peak_kb']/1024))
    return v
def design(c):
    x=start(c)
    return [x]+[x+sgn*p for sgn in (1,-1) for p in np.diag(PL['initial_stencil'])]
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=int(sys.argv[1])) as pool:
        pts=[(c,design(c)[i]) for i in range(int(sys.argv[2]),int(sys.argv[3])) for c in CASES]
        list(pool.map(lambda a:solve(*a),pts))
