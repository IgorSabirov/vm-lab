"""Use the authors' 4096-node LINX thermal integrator and native abundance/weak-rate functions."""
from fractions import Fraction
from pathlib import Path
import run,sys,json,numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
ref=Path('original/bbn_158kev/reference')
sys.path.insert(0,str(ref.resolve()))
import annni_bbn_bridge as bridge
path=Path('validation/check_thermal.py').resolve()
body='def fast_segment('+path.read_text().split('def fast_segment(')[1].split('out={}')[0]
pl=np.load('validation/plasma.npz')
tab=CubicSpline(pl['x'],pl['coeff']);norm=float(pl['norm'])
exec(compile(body,str(path),'exec'))
p=Path('tabulated')
p.mkdir(exist_ok=True)
pre,r0=run.pre_release(0.,4.)
# Explicit unity eta_fac makes the call signature identical to bbn.py.
class Model:
    def __init__(self):
        self.weak_rates=run.abund.weak_rates
        self.model=run.abund
    def __call__(self,*a,**k):
        return self.model(*a,eta_fac=run.jnp.asarray(1.),**k)
run.abund=Model()
for name,F,ratio in [('control_control',0,0),('pulse_A',1,Fraction(19,144)),('pulse_B',1,Fraction(5,36)),
                      ('half_A',Fraction(1,2),Fraction(19,144)),('half_B',Fraction(1,2),Fraction(5,36)),
                      ('equal_B',Fraction(19,20),Fraction(5,36))]:
    print('Thermal and nuclear run',name,flush=True)
    h=run.history(pre,r0,0.,1/3,float(F*ratio),1024,external=F!=0)
    run.run_case(name,h,1/3,p,ref,bridge)
    if F in (0,1):
        baseline=json.loads(Path('validation/tabulated.json').read_text())
        result=json.loads((p/(name+'.json')).read_text())
        assert abs(baseline[name]['Ntotal']-result['N_eff_rad'])<1e-12
# The six requested pulse runs are independent of the two reservoir controls.
print('Pulse runs complete',flush=True)
import scale
for case,w in [('radiation',1/3),('dust',0.)]:
    pre,r0=run.pre_release(1.,3*(1+w))
    for lab in ('A','B'):
        key=case+'_'+lab
        print('Thermal and nuclear run',key,flush=True)
        h=run.history(pre,r0,1.,w,run.R_WORD[lab],1024,external=False)
        run.run_case(key,h,w,p,ref,bridge)
