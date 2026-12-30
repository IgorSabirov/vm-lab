"""24 new unseeded clouds in LJ units. Every realized main body is kept."""
from run import ROOT,growth
from engine import *
import sys
def gas(i):
    rng=np.random.default_rng(90630100+i)
    x=cloud(rng,0,1672,.28,1.04)
    v=vtemp(x,rng.standard_normal(x.shape),.25)
    return x,v
def assemble(i):
    f=ROOT/'starts'/f'{i:02d}.npz'
    f.parent.mkdir(exist_ok=True)
    if f.exists():return
    gx,gv=gas(i)
    fx,fv,fac,thermo=growth(gx,gv)
    cc=comps(fx,1.48);keep=cc[0]
    print(i,len(keep),list(map(len,cc[1:4])),round(T(fv[keep]),6),flush=True)
    np.savez(f.with_suffix('.part.npz'),gx=gx,gv=gv,fx=fx,fv=fv,fac=fac,thermo=thermo,keep=keep,
              x=fx[keep],v=fv[keep],seed=90630100+i)
    f.with_suffix('.part.npz').replace(f)
if __name__=='__main__':assemble(int(sys.argv[1]))
