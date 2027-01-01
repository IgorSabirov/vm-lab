"""Recompute LINX Yp and D/H after fitting. Same settings as included #266 bbn.py.
Poll or consume finished search JSON. One built model shared by all cases.
No result is fed back into the fitter.
"""
from pathlib import Path
import json,csv,sys,time,hashlib,os
import numpy as np
from bbn import jax,jnp,AbundanceModel,NuclearRates,const
root=Path(__file__).resolve().parent
out=Path(sys.argv[1]).resolve()
cases=['control_control','pulse_A','pulse_B']
modes=['noee','lowee']
expected={x['file']:x['sha256'] for x in json.loads((root/'sources.json').read_text())}
def sh(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sh(root/'bbn.py')==expected['original/cmb_sixfit/bbn.py']
t=time.monotonic()
model=AbundanceModel(NuclearRates(nuclear_net='key_PRIMAT_2023',interp_type='linear'))
def direct(case,x):
    p=root/'histories'/(case+'.csv')
    assert sh(p)==expected['original/bbn_158kev/histories/'+p.name]
    h=np.genfromtxt(p,names=True,delimiter=',')
    data=[jnp.asarray(a) for a in (h['rho_gamma'],h['rho_one_nu'],h['rho_dr']+h['rho_X'],h['p_extra'])]
    sol=model(*data,a_vec=jnp.asarray(h['a']),t_vec=jnp.asarray(h['t_s']),eta_fac=jnp.asarray(x/float(const.Omegabh2)),
              sampling_nTOp=150,rtol=2e-8,atol=2e-12,max_steps=16384,save_history=True)
    y=np.asarray(sol.evaluate(sol.t1))
    assert np.min(y)>=0 and np.isfinite(y).all()
    return float(4*y[5]),float(y[2]/y[1]),int(sol.stats['num_steps'])
def best(c,m):
    paths=[out/br/(c+'_'+name+'.json') for br in ['primary','secondary','polish'] for name in modes]
    if not all(f.exists() for f in paths):return
    docs=[json.loads(f.read_text()) for f in paths]
    if any(d['stop']=='active' for d in docs):return
    proposals=[d['start'] for d in docs if d['label']=='primary']+[a['proposal'] for d in docs for a in d['steps']]
    return min(proposals,key=lambda r:r['sum']-r['lowE']+(r['lowE_smooth'] if m=='lowee' else 0.))
def compute(c,m,key,wb,y):
    yy,dh,steps=direct(c,wb)
    print('LINX',c,m,key,wb,yy,dh,yy-y,'seconds',time.monotonic()-t,flush=True)
    return dict(case=c,mode=m,key=key,omega_b=wb,Yp_interpolated=y,Yp_direct=yy,Yp_difference=yy-y,D_H_direct=dh,steps=steps)
def main():
    b=next(csv.DictReader((root.parent/'data/bbn_input.csv').open()))
    r=compute(cases[0],'reference','control',.02242,float(b['LINX_Yp']))
    assert abs(r['Yp_difference'])<5e-6
    with (out/'direct_bbn.csv').open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r));w.writeheader();w.writerow(r);f.flush()
        pending=[(c,m) for c in cases for m in modes]
        while pending:
            wait=True
            for c,m in pending.copy():
                z=best(c,m)
                if not z:continue
                w.writerow(compute(c,m,z['key'],z['omega_b'],z['Yp']));f.flush()
                pending.remove((c,m));wait=False
            if wait:
                if '--wait' not in sys.argv or time.monotonic()-t>3600:raise RuntimeError(pending)
                time.sleep(4)
if __name__=='__main__':main()
