"""Native PRIMAT small-network driver on the supplied common background and weak rates."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.interpolate import PchipInterpolator
from primat.config import PRIMATConfig
from primat.plasma import Plasma
from primat.background import CustomBackground
from primat.main import PRIMAT


def run(path, weak_path, include_x_radiation):
    data=np.genfromtxt(path,delimiter=',',names=True)
    T,tn=data['T_MeV'],data['T_nu_MeV']
    weak=np.genfromtxt(weak_path,delimiter=',',names=True)

    class MatchedConfig(PRIMATConfig):
        @property
        def T_start_nucl(self):
            return T[0]*self.MeV_to_Kelvin

    class MatchedBackground(CustomBackground):
        def _setup_neutrino_history(self):
            self._Tnue_of_Tg=PchipInterpolator(T[::-1],tn[::-1])
            self._Tnumu_of_Tg=self._Tnutau_of_Tg=self._Tnue_of_Tg
            self.Tg_vec=T[::-1]
            self.Tnue_vec=tn[::-1]

        def _setup_weak_rates(self):
            # The tables are already in s^-1; retain PRIMAT's raw normalisation.
            self._norm_weak_rates=1/self.cfg.tau_n
            grid=weak['T_MeV']*self.cfg.MeV_to_Kelvin
            f=weak['n_to_p_s_inv']/self._norm_weak_rates
            b=weak['p_to_n_s_inv']/self._norm_weak_rates
            self.weak_nTOp_raw=lambda T_K: np.interp(T_K,grid,f)
            self.weak_pTOn_raw=lambda T_K: np.interp(T_K,grid,b)

        def rho_nu_total_final(self):
            total=3*data['rho_one_nu'][-1]+data['rho_dr'][-1]
            if include_x_radiation:
                total+=data['rho_X'][-1]
            return T[-1],total

    cfg=MatchedConfig(dict(network="small",rate_grid_npts=4000,Omegabh2=.02242,tau_n=879.4,verbose=False,
        spectral_distortions=False,incomplete_decoupling=False,T_end_MeV=float(T[-1])))
    with TemporaryDirectory() as tmp:
        table=Path(tmp)/'history.tsv'
        np.savetxt(table,np.column_stack([T,data['t_s'],data['a']]),delimiter='\t',header='T\tt\ta',comments='')
        model=PRIMAT(background=MatchedBackground(cfg,Plasma(cfg),str(table)))
        model.solve(progress=False)
    return {k:float(model.results[k]) for k in ['YPBBN','DoH','Neff']}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('history',type=Path)
    p.add_argument('weak',type=Path)
    p.add_argument('--radiation-x',action='store_true')
    args=p.parse_args()
    result=run(args.history,args.weak,args.radiation_x)
    print(json.dumps(result),flush=True)
    args.history.with_suffix('.native.json').write_text(json.dumps(result,indent=2)+'\n')
