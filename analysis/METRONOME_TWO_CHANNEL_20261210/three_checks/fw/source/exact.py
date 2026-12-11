from ctypes import CDLL,c_double,c_int
import csv
import numpy as np
from scipy.optimize import root
from model import ROOT,p,ptr,scale,orbit,Model,write
lib=CDLL(str(ROOT/'harmonic.so'))
lib.harmonic.argtypes=[ptr,ptr,c_double,c_double,c_double,c_double,c_int,ptr,ptr]

def particular(m,f,variation,phase,grid):
    end=np.empty(12);out=np.empty(12)
    v=np.ascontiguousarray(variation*scale)
    lib.harmonic(p(m.q),p(v),m.r_mm/1000,m.T,f,phase,grid,p(end),p(out))
    return end/scale,out[::2]+1j*out[1::2]

def exact(m,f,grid=6144):
    b=particular(m,f,np.zeros(12),0.,grid)[0]+1j*particular(m,f,np.zeros(12),-np.pi/2,grid)[0]
    z=np.exp(2j*np.pi*f*m.T)
    u=np.linalg.solve(z*np.eye(12)-m.M,b)
    real,h1=particular(m,f,u.real,0.,grid)
    imag,h2=particular(m,f,u.imag,-np.pi/2,grid)
    residual=np.linalg.norm(real+1j*imag-z*u)/np.linalg.norm(u)
    return h1+1j*h2,u,b,residual

def load_orbit(r):
    files=list((ROOT/'cache').glob('*_*.npz'))
    near=min(files,key=lambda path:abs(float(path.name.split('_')[0])-r))
    with np.load(near) as a:
        return orbit(r/1000,(a['q'],float(a['T'])))

def run():
    guess=np.array([73.65,8.8494]);results=[]
    for grid in (3072,6144,12288):
        models={}
        def residual(params):
            r,f=params
            if r not in models:models[r]=Model(r,*load_orbit(r),grid)
            h,*_=exact(models[r],f,grid)
            return np.array([h[4].real,h[4].imag])*1e9
        sol=root(residual,guess,options={'xtol':3e-12})
        assert np.linalg.norm(residual(sol.x))<2e-6
        m=models[sol.x[0]];h,_,_,err=exact(m,sol.x[1],grid)
        old=residual(guess)
        results.append(dict(grid=grid,radius_mm=sol.x[0],freq_Hz=sol.x[1],B_abs_nrad=abs(h[4])*1e9,
                            C_abs_nrad=abs(h[5])*1e9,previous_root_residual_nrad=np.linalg.norm(old),boundary_error=err))
        print(results[-1],flush=True)
        guess=sol.x
        write('direct_roots.csv',results)
    # Norm and orientation of local Jacobian, both controls varied independently.
    r,f=guess
    slopes=np.column_stack(((residual([r+.005,f])-residual([r-.005,f]))/.01,
                            (residual([r,f+1e-6])-residual([r,f-1e-6]))/2e-6))
    write('root_jacobian.csv',[dict(component=name,per_mm=v[0],per_Hz=v[1]) for name,v in zip(('real','imag'),slopes)])
if __name__=='__main__':run()
