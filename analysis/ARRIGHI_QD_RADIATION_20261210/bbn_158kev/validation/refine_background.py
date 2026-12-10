from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import run
def fine(x0,x1,state,rx,dr,lr,n):
 def f(x,y):return np.asarray(run.rhs(np.float64(x),y,np.float64(rx),np.float64(dr),np.float64(lr),np.float64(n)))
 sol=solve_ivp(f,(x0,x1),state,method='DOP853',first_step=1e-4,rtol=3e-10,atol=[1e-12,1e-12,1e-12],max_step=.035,dense_output=True)
 assert sol.success
 return sol
run.segment=fine
pre,r0=run.pre_release(0.,4.)
out={}
for lab in ('control','A','B'):
 h=run.history(pre,r0,0.,1/3,run.R_WORD[lab],1024,external=lab!='control')
 na=3*h['rho_one_nu'][-1]/h['rho_gamma'][-1]/run.C_NU
 nd=h['rho_dr'][-1]/h['rho_gamma'][-1]/run.C_NU
 out[lab]={'N_active':na,'N_dr':nd,'N_eff':na+nd}
 print(lab,out[lab],flush=True)
Path(__file__).with_name('refined.json').write_text(json.dumps(out,indent=2)+'\n')
