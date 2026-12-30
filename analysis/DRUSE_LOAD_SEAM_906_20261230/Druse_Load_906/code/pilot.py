from probe import scale
from run import *
tag=sys.argv[1]
dose=float(sys.argv[2])
z=np.load(ROOT/'input'/f'{tag}.npz');x,v=z['x'],z['v']
dv=scale(x,v,axis,dose)
b,w,ee=strike(x,v,dv)
cc=comps(b,2.3); a=dz(x)@axis>0
print(tag,dose,len(x),list(map(len,cc[:3])),round(float(((w[a].mean(0)-w[~a].mean(0))@axis)),3),flush=True)
np.savez(ROOT/'pilot'/f'{tag}_{dose:.2f}.npz',bx=b,bv=w,dv=dv,ener=ee)
