"""Upper bound from the coherent-state metric, applied only AFTER evolution."""
import cmath
from collections import defaultdict
import numpy as np
from .sector import physical

def measure(r,q0):
    # For any partition and anchor h the residual is bounded above by
    # ||sum_f a_f exp(i Im(h* f))|| + sum_f ||a_f|| |f-h|.
    # This includes the FULL remainder even when f and h nearly coincide.
    # No projected vector is returned to the dynamics.
    groups=defaultdict(list)
    key0=physical(*r.mech.start)
    target=(*r.initial,key0,0,0)
    groups[target].append((0j,-q0))
    labels={}
    distances={}
    for (n,b,w,i,f),a in r.z.items():
        if i not in labels:
            x,v=r.mech.states[i]
            k=physical(x,v)
            labels[i]=k
            distances[k]=(float(abs(x-r.mech.start[0]).max()),float(abs(v-r.mech.start[1]).max()))
        # Bins affect tightness of a triangle bound only. No small term is dropped.
        g=(n,b,w,labels[i],round(f.real*16),round(f.imag*16))
        groups[g].append((f,a))
    off=field=amp=dx=dv=0.
    for k,terms in groups.items():
        f0=terms[0][0]
        acc=0j
        tail=0.
        for f,a in terms:
            acc=acc+a*cmath.exp(1j*(f0.conjugate()*f).imag)
            tail+=float(np.linalg.norm(a))*abs(f-f0)
        size=float(np.linalg.norm(acc))
        field+=tail
        if k==target:amp=size
        else:off+=size
        x,v=distances.get(k[3],(0.,0.))
        dx+=x*(size+tail);dv+=v*(size+tail)
    return dict(lattice_x=dx,lattice_v=dv,field=field,amplitude=amp,noninitial=off,ket_bound=off+field+amp)
