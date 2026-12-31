"""Break down finite perturbation outcomes, retaining failed geometric tests."""
from finite import *
from grains import _polar
def audit(h):
    q=dict(np.load(I/'start.npz'));out=[]
    for path in sorted(O.glob(f'branch{h}_*.npz')):
        ca=np.load(path)
        for i,x in zip(ca['saved'],ca['x']):
            k,_,tri,normals,err,ids,n=look(x)
            y=x[q['b']];a=q['xb']-q['xb'].mean(0);b=y-y.mean(0)
            U=_polar(b.T@a);R=U@q['R0'];d=(q['xb'].mean(0)-y.mean(0)@U)@q['R0']+q['d0']
            Y=x[G[3:]]@R+d;axis=q['N'][2]
            for c,yy in zip(G[3:],Y):
                error=err[tri[:,0]==c];sel=np.where(ids==c)[0]
                angle=float(np.rad2deg(np.arccos(np.clip(abs(n[sel[0]]@R@axis),0,1)))) if len(sel) else None
                height=float(abs(yy@axis));radius=norm(yy)
                reasons=[]
                for item,satisfied in [('HCP',k[c]==2),('D12',len(error)>0),('D5',len(sel)>0),('angle',angle is not None and angle<=12),('offset',height<=.55),('radius',radius<=5)]:
                    if not satisfied:reasons.append(item)
                out.append(dict(h=h,trial=path.stem.split('_')[1],i=i,center=c+512,label='UFH'[k[c]],D12_pairs=len(error),best_error=min(error,default=''),angle=angle,height=height,radius=radius,first_failure=reasons[0] if reasons else 'registered'))
    return out
if __name__=='__main__':
    rows=audit(8)+audit(9);assert len(rows)==90
    write('event_tests',rows)
