"""Diagnostic quartet around the first positive one-sided control."""
from run import *
from observe import analyze,reference,scan
from layers import choose,candidates,template
import run as protocol
import csv
root='3m';b=5;s='CL'
def measure(t):
    tag,b,j,h,s=t
    fn=file(t)
    a=analyze(t)[0]
    with np.load(fn) as w:X=w['x'];F=w['F']
    x,v,m,n=initial(root,b,j,s)
    assert np.array_equal(X[0],x)
    ref=reference(root)
    times=[];members=[]
    R,d,_=ex.fit(x[:m],X[-1,:m])
    comp=ex.largest(F[0])
    for step,y in enumerate([*X,*F]):
        k=m if step<=10 else 0
        if k:
            Q,z,_=ex.fit(x[:m],y[:m])
        else:
            H,l,_=ex.reg(F[0],y,comp)
            Q,z=H@R,l@R+d
        w=y@Q+z
        _,_,_,_,_,ids,A=ex.look(y)
        mask=(abs(A@Q@n)>=np.cos(np.deg2rad(12)))&(abs(w[ids]@n)<=.55)
        hit=ids[mask]
        item,groups=scan(w,n,ref)
        pure=[a for a,r in groups.items() if min(r)>=k]
        info=dict(step=h,j=j,stage='growth' if k else 'free',time=6*step if k else round(60+1.2*(step-11),2))
        times.append(dict(**info,Ydon=sum(hit<k),Ynew=sum(hit>=k),Yids=ex.ids(hit[hit>=k]-k),Cdon=sum(a<k for a in groups),
            Cnew=sum(a>=k for a in groups),C19=len(pure),C19ids=ex.ids(sorted(a-k for a in pure)),same=item['same'],opposite=item['opposite']))
        for u,r in groups.items():
            members.append(dict(**info,center=u-k,mater_donor=sum(g<k for g in r),sites=ex.ids([g-k for g in r])))
    assert times[-1]['Ynew']==a['Y'] and times[-1]['C19']==a['plane']
    full=[{r['center']:set(map(int,r['sites'].split())) for r in members if r['stage']==u['stage'] and r['time']==u['time'] and r['mater_donor']==0} for u in times[-7:]]
    stable={i for i in full[0] if all(v.get(i)==full[0][i] for v in full[1:])}
    a.update(stable19=ex.ids(sorted(stable)),joint=ex.ids(sorted(stable&set(map(int,a['stable_ids'].split())))))
    return a,times,members
if __name__=='__main__':
    dest=OUT
    protocol.OUT=dest/'counter'
    os.environ['STATE']=str(protocol.OUT/'state')
    data=[]
    for j in range(4):
        t=(root,b,j,2,s)
        if '--measure' not in sys.argv:launch(t)
        data.append(measure(t))
        print(j,'refined',data[-1][0]['Y'],data[-1][0]['plane'],flush=True)
    protocol.OUT=dest
    for j in range(4):data.append(measure((root,b,j,4,s)))
    for i,name in enumerate(['counter','counter_time','counter_sites']):
        ex.savecsv(dest/'results'/(name+'.csv'),[z[i] for z in data] if not i else [r for z in data for r in z[i]])
