"""Separate implementation. Decimal reaggregation for #286. Matrix evolution for #287."""
from pathlib import Path
from decimal import Decimal as D, getcontext
import numpy as np, sys, json, csv
from scipy.integrate import solve_ivp
from scipy.optimize import root
getcontext().prec=45
base=Path(__file__).resolve().parent
dest=Path(sys.argv[1])
a=base/'analysis/M1_S64G_20261216'
b=base/'analysis/PROFUMO_DM_M1_20261216/bbn_m1'
def table(p):
    with p.open(newline='') as f:
        return list(csv.DictReader(f))
def keyed(p,keys):
    rows=table(p)
    d={tuple(row[k] for k in keys):row for row in rows}
    assert len(rows)==len(d)
    return d
checks=[]
def check(name,key,unit,ref,new,tol):
    r,s,e=map(lambda x:D(str(x)),(ref,new,tol))
    err=abs(s-r)
    checks.append((name,'/'.join(map(str,key)),unit,r,s,err,err/abs(r) if r else '',e,err<=e))
def rms(x):
    return (sum(v*v for v in x)/len(x)).sqrt()
def read286(p):
    rows=table(p)
    out={(int(r['cycle']),int(r['meter'])):D(r['A_minus_S_s'])*D('1e15') for r in rows if D(r['A_minus_S_s']).is_finite()}
    return out
def prev(y,k):
    t,j=k
    return y[k]-y.get((t-1,j),D(0))
def part286():
    src={l:read286(a/'data'/(l+'_events.csv')) for l in ('physical','zero','unprojected','coarse','static','off')}
    keys=[(t,j) for t in range(1,65) for j in range(1,8)]
    for m in src.values(): assert sorted(m)==keys
    tab=keyed(a/'M1_S64G.csv',['tick','meter'])
    assert len(tab)==448
    y={k:src['physical'][k]-src['zero'][k] for k in keys}
    for key in keys:
        row=tab[tuple(map(str,key))]
        for col,new in [('gravity_fs',y[key]),('period_gravity_fs',prev(y,key)),('A_minus_S_0_fs',src['zero'][key]),('A_minus_S_G_fs',src['physical'][key])]+[(z+'_gravity_fs',src[z][key])for z in ('static','off','coarse')]:
            check('286.'+col,key,'fs',row[col],new,'1e-10')
    for name in ['physical','zero']:
        first=read286(dest/'286'/('replay_'+name+'_events.csv'))
        assert sorted(first)==keys[:7]
        for k,v in first.items():check('286.fresh.'+name,k,'fs',src[name][k],v,'0.01' if name=='physical' else '0')
    assert not any(src['zero'].values())
    peak=max(y,key=lambda k:abs(y[k]))
    assert peak==(54,4)
    print('286 peak',peak,y[peak],'grid max',max(abs(y[k]-src['coarse'][k])for k in keys),'unprojected max',max(map(abs,src['unprojected'].values())))
    for n in (1,32,64):
        print('286 rms',n,rms([y[n,j] for j in range(1,8)]))
    for row in table(a/'data/blocks.csv'):
        window=(int(row['first']),int(row['last']))
        sub=[k for k in keys if window[0]<=k[0]<=window[1]]
        assert len(sub)==56
        for col,series in [('',y),('static_',src['static']),('off_',src['off'])]:
            for attr,fn in [('period_',prev),('tick_',lambda x,k:x[k])]:
                v=rms([fn(series,k)for k in sub])
                field=col+attr+'rms_fs'
                check('286.'+field,window,'fs',row[field],v,'5.1e-9')
                if window[1]==64: print('286 last window',field,v)
    z=dict(y)
    z[keys[0]]+=1
    z[keys[1]]-=1
    assert sum(z.values())==sum(y.values())
    assert [k for k in keys if y[k]!=z[k]]==keys[:2]
    print('synthetic signed-sum control: 2/2 changed cells detected')
def step287():
    for file,cols,col in [('ticks.csv',['step_us','load','mode','tick'],'time'),('equal_period.csv',['step_us','load','kick','tick'],'elapsed')]:
        ref=keyed(b/'out'/file,cols)
        fresh=keyed(dest/'287'/file,cols)
        assert ref.keys()==fresh.keys()
        for k,r in ref.items():
            check('287.fresh.'+file,k,'s',r[col],fresh[k][col],'1e-11')
            if file=='equal_period.csv':check('287.fresh.dt',k,'ns',r['dt_ns'],fresh[k]['dt_ns'],'0.01')
        print('287 fresh',file,len(ref),'max abs time error [s]',max(abs(D(ref[k][col])-D(fresh[k][col])) for k in ref))
def matrix_model(dm,dk):
    # Full coupled 8 by 8 mass matrix, independent of the C++ Schur elimination.
    m=.12+7*(.13+.019+.0086)
    p=.0086*.027-.019*.025
    I=.0086*.027**2+.019*.025**2
    grav=p*9.81*np.array([1]+[1.006]*3+[.994]*3)**2
    K=m*9.81/.35+dk
    C=m*.047
    mass=np.diag([m+dm]+[I]*7)
    def f(t,y):
        th=y[1:8]
        vel=y[9:]
        sign=np.tanh(vel*20)
        z=th*sign
        sin=np.sin(th)
        mass[1:,0]=mass[0,1:]=p*np.cos(th)
        r=np.empty(8)
        r[0]=-K*y[0]-C*y[8]+p*(sin@(vel**2))
        r[1:]=grav*sin-2.4e-6*vel+(.0000451/2)*sign*(np.tanh(20*(z+.192))-np.tanh(20*(z-.273)))
        return np.concatenate((y[8:],np.linalg.solve(mass,r)))
    return f
def integrate287():
    ref=keyed(b/'out/equal_period.csv',['step_us','load','kick','tick'])
    C=json.loads((b/'inputs/cycle.json').read_text())
    seed=np.array(C['y'])
    ix=[0,2,5,8,9,10,13]
    scale=np.array([.001,1.,1.,.01,8.,8.,8.])
    def expand(z):
        x=z*scale
        return np.insert(x[[0,1,1,1,2,2,2,3,4,5,5,5,6,6,6]],1,0.)
    def event(t,y):return y[1]
    event.direction=1
    def ivp(x,t,eps):
        q=solve_ivp(fun,(0,t),x,method='DOP853',rtol=eps,atol=eps*1e-3,events=event,max_step=.003)
        assert q.success
        return q
    outputs=[]
    for name in ('A','tuned'):
        r=ref['40',name,'0.0','1']
        fun=matrix_model(float(r['dm']),float(r['dk']))
        def residual(v):
            q=ivp(expand(v),.60,3e-13)
            assert len(q.t_events[0])==2
            return q.y_events[0][-1,ix]/scale-v
        v=root(residual,seed[ix]/scale,options={'eps':1e-12,'xtol':2e-11})
        norm=max(abs(residual(v.x)))
        assert norm<1e-9
        initial=expand(v.x)
        for eps in (2e-11,2e-12,2e-13):
            for kick in (0.,.35,-.35):
                state=initial.copy()
                state[13]+=kick
                state[14]-=kick
                events=ivp(state,3.5,eps).t_events[0][1:]
                assert len(events)==6
                if kick==0: period=events[0]
                for tick,t in enumerate(events,1):
                    key=('40',name,str(kick),str(tick))
                    delta=(t-tick*period)*1e9
                    if eps==2e-13:check('287.matrix.dt',key,'ns',ref[key]['dt_ns'],delta,'0.01')
                    outputs.append([name,eps,kick,tick,period,t,delta,norm])
                print('matrix',name,eps,kick,period,delta,norm,flush=True)
    with (dest/'matrix.csv').open('w',newline='')as f:
        w=csv.writer(f)
        w.writerow(['load','rtol','kick_rad_s','tick','period_s','elapsed_s','dt_ns','shooting_residual'])
        w.writerows(outputs)
if __name__=='__main__':
    part286()
    step287()
    integrate287()
    with (dest/'comparison.csv').open('w',newline='')as f:
        w=csv.writer(f)
        w.writerow(['claim','key','unit','reference','recomputed','abs_error','rel_error','atol','pass'])
        w.writerows(checks)
    failed=[r for r in checks if not r[-1]]
    print('checked',len(checks),'failed',len(failed),failed[:10])
    if failed:raise SystemExit(1)
