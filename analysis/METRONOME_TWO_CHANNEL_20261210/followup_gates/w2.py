from pathlib import Path
import ctypes as ct,subprocess,json,csv
import numpy as np
from scipy.constants import hbar
from tempfile import TemporaryDirectory
base=Path(__file__).resolve().parent
src=base/'src';M=.5928;tau=.005
orbit=np.array(json.loads((src/'orbit.json').read_text())['state_at_A_turn'])
# Preserve the original preparation time when taking the earlier observation.
cpp=(src/'com.cpp').read_text().replace('double delay,int n,int chirp','double delay,double prep_time,int n,int chirp')
cpp=cpp.replace('R(he)*t/(2*total)','R(he)*R(prep_time)/(2*total)').replace('chirp*a*sx/t','chirp*a*sx/R(prep_time)')
dyn=(src/'dynamics.cpp').read_text();core=dyn[dyn.index('using State'):dyn.index('extern "C" void advance')].replace('double','__float128')
for f in ('sin','cos','tanh'):core=core.replace('std::'+f+'(',f+'q(')
rows=[]
with TemporaryDirectory() as tmp:
    td=Path(tmp);(td/'w2.cpp').write_text(cpp);(td/'quad.inc').write_text(core)
    subprocess.run(['g++','-std=gnu++17','-O3','-shared','-fPIC','w2.cpp','-lquadmath','-o','w2.so'],cwd=td,check=True)
    lib=ct.CDLL(str(td/'w2.so'));ptr=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags='C_CONTIGUOUS')
    lib.widths.argtypes=[ptr,ct.c_double,ct.c_double,ct.c_double,ct.c_int,ct.c_int,ct.c_int,ptr]
    for k in range(7):
        he=hbar*10**k
        for release in (0,1):
            for chirp in (0,1,2):
                vals=[]
                for t in (tau/2,tau):
                    a=np.empty(3);lib.widths(orbit,he,t,tau,32,chirp,release,a);vals.append(a)
                s0,sh=vals[0][:2];st=vals[1][1];V0=s0**2
                rh=sh**2/V0;rt=st**2/V0
                c=(4*rh-rt-3)/2;b=2*(rt-2*rh+1)
                if release:assert max(abs(c+chirp),abs(b-1-chirp**2))<1e-8
                rows.append(dict(k=k,released=release,c_true=-chirp,sigma0_m=s0,sigma_half_m=sh,sigma_end_m=st,Vhalf_V0=rh,Vend_V0=rt,c_recovered=c,b_recovered=b,cov_recovered_SI=M*V0*c/tau,b_true=1+chirp**2))
with (base/'results/w2.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
