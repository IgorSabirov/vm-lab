"""Three six-port assignments from classical.csv. Autonomous runs and a separate intervention.
All seven oscillators have identical parameters. No internal gravity.
"""
from compare import *
import zipfile,io
s=np.ones(7)
archive=out.parent/'inputs/Reading_906.zip'
with zipfile.ZipFile(archive) as z:
    rows=list(csv.DictReader(io.StringIO(z.read(next(n for n in z.namelist() if n.endswith('results/classical.csv'))).decode())))
words=[r['colors'] for r in rows if r['t']=='0']
assert words==['132231','213312','321123']
H=.5661983847500274/2
def run_trits(R,kind,vel,level):
    K,N,edges=system(R,kind)
    method=['direct','shift'][level]
    D=3*N;mass=m+load
    def prepare(vs):
        y0=np.zeros(14+2*D);y0[7:14]=vs
        if method=='shift':
            y0[14+D:14+D+21]=(b/mass*y0[7:14,None]*axis).ravel()
        return y0
    y0=prepare(vel)
    def rhs(t,y):
        q=y[:7];v=y[7:14];x=y[14:14+D];w=y[14+D:]
        sign=np.tanh(v/.05);st=np.sin(q);hc=b*np.cos(q)
        tau=9.81*b*s*s*st-2.4e-6*v+2.255e-5*sign*(np.tanh(20*q*sign+3.84)-np.tanh(20*q*sign-5.46))
        if kind=='locked':return np.concatenate((v,tau/J,w,w*0))
        if method=='shift':
            x=x.copy();x[:21]-=(b/mass*st[:,None]*axis).ravel()
        force=-(K@x);f=force[:21].reshape(7,3)@axis
        if method=='direct':
            ac=(f+b*st*v*v-hc*tau/J)/(mass-hc*hc/J)
            aq=(tau-hc*ac)/J
            acc=force/m;acc[:21]+=((ac-f/m)[:,None]*axis).ravel()
        else:
            aq=(tau-hc*(f+b*st*v*v)/mass)/(J-hc*hc/mass)
            acc=force/m;acc[:21]+=((f/mass-f/m)[:,None]*axis).ravel()
        return np.concatenate((v,aq,w,acc))
    opts=dict(method="DOP853",max_step=[.001,.0005][level],atol=1e-13/10**level,rtol=1e-10/10**level)
    def rising(t,y):return y[3]
    rising.direction=1
    sol=solve_ivp(rhs,(0,.65),y0,events=rising,dense_output=True,**opts)
    assert sol.success and len(sol.t_events[0])==2
    tick=sol.t_events[0][-1]
    a=sol.sol(H)
    # Reset only for the diagnostic branch, keep unmodified outer positions and velocities.
    dn=3*system(R,'flat')[1]
    diff=np.r_[a[14+dn:14+D],a[14+D+dn:]]
    common=prepare(np.ones(7)*speed)
    common[14+dn:14+D]=a[14+dn:14+D]
    common[14+D+dn:]=a[14+D+dn:]
    ret=solve_ivp(rhs,(0,.65),common,events=rising,**opts)
    assert ret.success and len(ret.t_events[0])==2
    return tick,ret.t_events[0][-1],diff
def main():
    values=[]
    for R,kind in [(1,'flat'),(1,'live'),(2,'flat'),(2,'live')]:
        for level in range(2):
            ext=[]
            for i,w in enumerate(words):
                vel=np.array([{'1':1,'2':-1,'3':0}[c] for c in w[:3]+'1'+w[3:]])*speed
                t,u,e=run_trits(R,kind,vel,level)
                ext.append(e)
                v=[R,kind,level,w,t,u];values.append(v);print(v,flush=True)
            if kind=='live':
                A=np.array(ext)
                V=A.copy();V[:,A.shape[1]//2:]*=te
                print('Exterior state singular values [m]',np.linalg.svd(V,compute_uv=False),flush=True)
                assert np.linalg.matrix_rank(V)==3
            elif kind=='flat':assert len(set(x[-1] for x in values[-3:]))==1
            if level:assert max(abs(a[k]-b[k]) for a,b in zip(values[-6:-3],values[-3:]) for k in (-1,-2))<1e-10
    with (Path(__file__).parent/'trits.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow('R support level colors autonomous_tick_s after_common_reset_tick_s'.split());w.writerows(values)
if __name__=='__main__':main()
