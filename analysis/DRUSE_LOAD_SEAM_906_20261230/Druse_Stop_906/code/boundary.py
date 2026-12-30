"""Re-run any main branch with a mismatch of internal shift and geometric crossing counts.
Reproduce all 641 shift counts and all 35 coordinate and velocity arrays.
Record whether any mismatch involves atoms away from the cell boundary.
"""
from observe import ROOT,init
import sys,numpy as np
def flags():
    for p in sorted((ROOT/'paths').glob('box*.npz')):
        with np.load(p) as z:
            L=float(z['cell'])
            out=np.any(np.abs(z['x']-z['offset'])>=L/2,axis=2).sum(1)
            if np.any(out!=z['cross'][z['k']//60]):yield p.stem
def inspect(tag):
    from engine import MD
    folder=ROOT/'boundary';folder.mkdir(exist_ok=True)
    with np.load(ROOT/'paths'/(tag+'.npz'))as q:
        X=q['x'];V=q['v'];idx=q['k']//60;shifts=q['cross'];off=q['offset'];L=float(q['cell'])
        energy=q['energy']
    g,key,s=tag.split('_');x,v,_=init(key,0 if g=='box0'else .9)
    x=x-off;v=v if s=='p'else -v
    m=MD(x,v,cell=L);prev=x.copy()
    summed=np.zeros_like(x,dtype=int)
    physical=[];changed=[];far=[];raw_out=[]
    for j in range(641):
        if j:m.run(60)
        wrapped=m.get('x');summed-=np.rint((wrapped-prev)/L).astype(int);prev=wrapped
        total=wrapped+L*summed
        assert m.E()/len(v)==energy[j]
        if j in idx:
            k=np.flatnonzero(idx==j)[0]
            assert np.array_equal(total+off,X[k])and np.array_equal(m.get('v'),V[k])
        shift=np.any(summed!=0,axis=1);actual=np.any((total< -L/2)|(total>=L/2),axis=1)
        assert shift.sum()==shifts[j]
        diff=shift!=actual
        physical.append(int(actual.sum()));changed.append(int(diff.sum()))
        gap=np.max(np.abs(wrapped),axis=1)-L/2
        assert np.all(gap[diff]>=-1.e-11)
        far.append(max(0.,float(gap[diff].max(initial=0.))))
        raw_out.append(max(0.,float(gap.max())))
    m.close()
    assert max(raw_out)<=.35/2+1.e-10
    np.savez_compressed(folder/(tag+'.npz'),physical=physical,changed=changed,far=far,raw_out=raw_out)
    print(tag,'exact dynamics reproduced','largest overshoot',max(raw_out),flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:print(*flags(),sep='\n')
    else:inspect(sys.argv[1])
