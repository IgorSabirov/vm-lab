"""Reintegrate the 17 archived thermal histories with the pinned upstream PRIMAT network kernel."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import json,csv,os
import numpy as np
from scipy.integrate import solve_ivp
from paired.kernel import get_kernel,SPECIES
ROOT=Path(__file__).resolve().parent
SOURCE=ROOT/'paired'
DEST=ROOT/'results'
SETS=json.loads((SOURCE/'SUMMARY.json').read_text())['cases']
A=np.asarray([1,1,2,3,3,4,7,7])
KB=1./(1.160451812*1e4*1e6)
def observable(y):
    return np.array([y[2]/y[1],4*y[5],(y[6]+y[7])/y[1]])
def replay(name, controls=None):
    path=SOURCE/'cases'/name
    doc=json.loads((path/'canonical.json').read_text())
    h=doc['history'];z=SETS[name]
    if controls:z=dict(z,**controls)
    lt,la,lg=[np.log(h[key]) for key in ('time_s','scale_factor','T_gamma_MeV')]
    with np.load(SOURCE/'cases'/('extra' if name=='extra' else 'baseline')/'plasma.npz')as p:
        tw,fw,bw=[p[key] for key in ('weak_T_MeV','n_to_p_s_inv','p_to_n_s_inv')]
        rho0=(p['rho_b_g_cm3']*np.asarray(h['scale_factor'])**3)
        assert np.ptp(rho0)/rho0[0]<2e-14
        rho0=float(np.median(rho0))
    rx=doc['rates']['reactions']
    t9=[np.array(r['T9'])for r in rx];vals=[np.array(r['values'])for r in rx]
    with np.load(path/'rate_parameters.npz') as d:
        abc=d['reverse_alpha_beta_gamma']
    with np.load(path/'linx.npz') as d:
        time=d['time_s'];lin=d['Y'];assert d['species'].tolist()==SPECIES
    with np.load(path/'primat.npz')as d:
        prim=d['Y'];assert np.array_equal(time,d['time_s'])
    kernel=get_kernel(doc)
    fac=KB*1.e9
    edge=np.exp(np.interp(np.log(fac*10.),lg[::-1],lt[::-1]))
    traj=np.empty_like(lin)
    y0=lin[0].copy()
    methods=[];evals=0
    for i,(start,stop) in enumerate(((time[0],edge),(edge,time[-1]))):
        def inputs(v):
            u=np.log(v+start);T=np.exp(np.interp(u,lt,lg))
            T9=T/fac if i==0 else min(T/fac,10.)
            f=np.zeros(len(rx)) if i==0 else np.array([np.interp(T9,t,r,left=0.,right=0.)for t,r in zip(t9,vals)])
            r=np.empty(2+2*len(rx))
            r[:2]=[np.interp(T,tw,fw),np.interp(T,tw,bw)]
            r[2::2]=f
            r[3::2]=abc[0]*T9**abc[1]*np.exp(abc[2]/T9)*f
            return rho0*np.exp(-3*np.interp(u,lt,la)),r
        for method in ('BDF','Radau'):
            sol=solve_ivp(lambda v,y:kernel.rhs(y,*inputs(v)),(0.,stop-start),y0,method=method,
              rtol=z['rtol'],atol=z['atol_primat'],jac=lambda v,y:kernel.jacobian(y,*inputs(v)),
              first_step=1.e-10 if not i else 1.e-20,dense_output=True)
            evals+=sol.nfev
            methods.append((method if sol.success else 'fail_'+method)+str(i))
            if sol.success:break
        assert sol.success,sol.message
        take=((time>=start)if i==0 else(time>start))&(time<=stop)
        traj[take]=sol.sol(time[take]-start).T
        y0=sol.y[:,-1]
    u,v,w=[observable(s[-1])for s in (traj,prim,lin)]
    assert np.all(np.isfinite(traj)) and np.all(traj[-1]>0)
    err=np.max(np.abs(traj@A-1));assert err<1.e-8
    dif=np.max(np.abs(traj-prim))
    result=dict(case=name,method=','.join(methods),nfev=evals,orig_nfev=z['primat_nfev'],mass=err,max_delta_abs_Y=dif)
    for label,vector in [('X',u),('vs_PR_ppm',1e6*np.log(u/v)),('vs_LX_ppm',1e6*np.log(u/w))]:
        result.update({label+'_'+key:x for key,x in zip(['D','Y','Li'],vector)})
    return result,traj
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('PAIRED_JOBS','2')))as pool:
        rows=[];trajectories={}
        for r,y in pool.map(replay,list(SETS)):
            print(r['case'],r['method'],r['nfev'],r['vs_PR_ppm_D'],r['vs_PR_ppm_Y'],r['vs_PR_ppm_Li'],flush=True)
            rows.append(r);trajectories[r['case']]=y
    with (DEST/'pair_replay.csv').open('w',newline='')as fp:
        w=csv.DictWriter(fp,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    np.savez_compressed(DEST/'pair_replay.npz',**trajectories)
