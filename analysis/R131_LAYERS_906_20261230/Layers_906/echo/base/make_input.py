import numpy as np,json,hashlib
from pathlib import Path
d=Path('data')
raw=json.loads((d/'canonical.json').read_text())
h=raw['history']
rate=raw['rates']
r=rate['reactions']
z=np.load(d/'thermal.npz')
params=np.load(d/'rate_parameters.npz')
assert rate['species']==['n','p','d','t','He3','a','Li7','Be7']
assert all(rr['T9']==r[0]['T9'] for rr in r)
def side(v):
    u=[rate['species'].index(s) for s,a in v.items() for i in range(a)]
    return u+[-1]*(2-len(u))
def dump(f,x):
    print(' '.join(str(v) for v in np.array(x).ravel()),file=f)
with open('inputs.dat','w') as f:
    rho0=h['scale_factor'][-1]**3*h['n_b_cm3'][-1]*1.6605390666e-24
    dump(f,[rho0,z['T0'],z['T1'],z['norm']])
    dump(f,np.load(d/'linx.npz')['Y'][0])
    dump(f,z['coeff'])
    dump(f,[side(rr['reactants'])+side(rr['products']) for rr in r])
    dump(f,r[0]['T9'])
    dump(f,[rr['values'] for rr in r])
    dump(f,params['reverse_alpha_beta_gamma'])
    for w in ('control_control',):
        dump(f,np.loadtxt(d/(w+'_weak.csv'),delimiter=',',skiprows=1))
    dump(f,[params[rr['id']] for rr in r])
