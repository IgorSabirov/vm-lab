"""Tabulate the LINX helium response to baryon density on each matched thermal history."""
import argparse
import json
import csv
from pathlib import Path
import jax
jax.config.update('jax_enable_x64',True)
import jax.numpy as jnp
import numpy as np
from linx.abundances import AbundanceModel
from linx.nuclear import NuclearRates
from linx import const

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('histories',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--fit-files',nargs='+',type=Path,help='Re-run LINX directly at fitted baryon densities')
    args=p.parse_args()
    fits=[json.loads(j.read_text()) for j in (args.fit_files or [])]
    model=AbundanceModel(NuclearRates(nuclear_net="key_PRIMAT_2023",interp_type="linear"))
    with args.output.open('w') as f:
        w=csv.writer(f); w.writerow(['case','omega_b','Yp','D_H'])
        for case in ('control_control','pulse_A','pulse_B'):
            h=np.genfromtxt(args.histories/(case+'.csv'),names=True,delimiter=',')
            data=[jnp.asarray(a) for a in (h['rho_gamma'],h['rho_one_nu'],h['rho_dr']+h['rho_X'],h['p_extra'])]
            knots=([r['omega_b'] for r in fits if r['case']==case] if fits else
                   [.019,.020,.021,.0215,.022,.02242,.02265,.023,.0235,.024,.025,.026])
            for ob in sorted(set(knots)):
                sol=model(*data,a_vec=jnp.asarray(h['a']),t_vec=jnp.asarray(h['t_s']),eta_fac=jnp.asarray(ob/float(const.Omegabh2)),
                          sampling_nTOp=150,rtol=2e-8,atol=2e-12,max_steps=16384,save_history=True)
                y=np.asarray(sol.evaluate(sol.t1))
                assert y.min()>=0
                w.writerow([case,ob,4*y[5],y[2]/y[1]]); f.flush()
            print(case,flush=True)
if __name__=='__main__': main()
