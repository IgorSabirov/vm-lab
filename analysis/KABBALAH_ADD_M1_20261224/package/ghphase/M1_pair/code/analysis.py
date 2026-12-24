from model import *
from collections import Counter
import csv,sys,json
dest=Path(sys.argv[1])
def write(n,rows):
    with (dest/n).open('w',newline='') as fp:
        d=csv.DictWriter(fp,fieldnames=list(rows[0]));d.writeheader();d.writerows(rows)
def mech(y):
    x=y[0];v=y[8];u=y[1:8];w=y[9:];q=np.cos(u)*b
    cross=q@w
    s=np.tanh(w/.05);z=s*u
    local=b*g*fac*np.sin(u)-2.4e-6*w+4.51e-5*s*.5*(np.tanh((z+.192)/.05)-np.tanh((z-.273)/.05))
    D=M-q@q/I
    a=(b*np.sin(u)@(w*w)-q@local/I-K*x-C*v)/D
    E=(K*x*x+M*v*v+I*w@w)/2+v*cross+b*g*fac@(np.cos(u)-1)
    return np.array([E,M*v+cross,-a*cross,a,cross/D])
def clean(row):
    return [x[np.isfinite(x)] for x in row]
def tvdiff(a,b):
    p,q=Counter(a),Counter(b)
    return sum(abs(p[k]-q[k]) for k in p.keys()|q.keys())/(4*len(a))
def study(n):
    f=np.load(dest/(n+'.npz'));adaptive=n.startswith('adaptive');steps=6 if adaptive else 64
    launch=np.load(dest/('run_'+n.split('_')[1]+'.npz'))['init']
    y=f['raw'].copy();y[:,1]=0.;y[:,0]=np.tile([-.001,.001],16);y[:,8]=.01
    if not adaptive:assert np.array_equal(y,f['y'])
    orig=np.array([mech(r) for r in y])
    swap=y.copy();swap[:,[0,8]]=y[np.arange(32)^1][:,[0,8]]
    ss=np.array([mech(r) for r in swap])
    sh=y.copy();sh[:,[0,8]]=y[(np.arange(32)+2)%32][:,[0,8]]
    assert np.array_equal(sh,y)
    assert np.array_equal(y[:,1:8],swap[:,1:8]) and np.array_equal(y[:,9:],swap[:,9:])
    assert Counter(map(tuple,y[:,[0,8]]))==Counter(map(tuple,swap[:,[0,8]]))
    snap=np.array([mech(r) for r in f['raw']])
    pre=[clean(x) for x in f['pre']]
    assert len(set(map(code,pre)))==1
    ps=[u for row in pre for r in phases(row) for u in r]
    premargin=min(abs(i*100%1-.5) for i in ps)/100
    v=f['times']; use=v[:,:,:,:];t=use[:,:,0,:steps]
    assert np.isfinite(t).all()
    clock=(t[:,1]-t[:,0]).mean(0)*5e5
    w1=np.mean(abs(np.diff(np.sort(t,axis=0),axis=1)),axis=(0,1))*5e5
    minmax=lambda a:[float(min(a)),float(max(a))]
    dt=(use[:,1,:,0]-use[:,0,:,0])*1e6
    A=use[:,:,1,0]/t[:,:,0]
    AC=np.floor(100*A+.5).astype(int)+300
    mw=np.mean((ss[:,2]-orig[:,2]))*5e5
    predicted=-K*np.mean(y[:,0]*orig[:,4])*1e6
    assert abs(mw-predicted)<1e-9
    ej,pj=np.max(abs(ss[:,:2]-orig[:,:2]),axis=0)
    ea,pa=np.max(abs(ss[:,:2]-snap[:,:2]),axis=0)
    r0=np.max(abs(f['raw']-y))
    if not adaptive: assert r0<2.e-11 and max(ej,pj,ea,pa)<1e-12
    o=dict(method=n,history=str(code(pre[0])),pre_margin=premargin,section_residual=r0,
      jump_E=ej,jump_P=pj,including_section_E=ea,including_section_P=pa,power_uW=mw,analytic_uW=predicted,
      Bmin_us=minmax(abs(dt[:,4]))[0],Bmax_us=minmax(abs(dt[:,4]))[1],Amin_us=min(abs(dt[:,1])),Amax_us=max(abs(dt[:,1])),
      Tmin_us=min(abs(dt[:,0])),Tmax_us=max(abs(dt[:,0])),W1_t4_us=w1[0],
      t4_us=clock[0],t7_us=clock[3],t8_us=clock[4],last_tick=3+steps,last_shift_us=clock[-1],
      first_mean_gt1=np.nonzero(abs(clock)>1.)[0][0]+4,
      Aflips=np.count_nonzero(AC[:,0]!=AC[:,1]),up=np.sum(AC[:,1]>AC[:,0]),down=np.sum(AC[:,1]<AC[:,0]),O329=np.sum(AC[:,0]==329),S329=np.sum(AC[:,1]==329),
      code_margin=min(abs(A.ravel()*100%1-.5))/100)
    # Cumulative joint digital records, with and without explicit channel/interval boundaries.
    J=[[],[]];times=[]
    for i in range(32):
        for branch in range(2):
            ev=clean(use[i,branch])
            ts=t[i,branch]
            J[branch].append(tuple(tuple((int(j)+4,int(w)+300) for j,w in zip(np.searchsorted(ts+1e-10,e),a)) for e,a in zip(ev,code(ev))))
            if n=='run_15.625':
                for k,(e,ph) in enumerate(zip(ev,phases(ev))):
                    for z,(u,rho) in enumerate(zip(e,ph)):
                        times.append(dict(row=i,branch='OS'[branch],channel=('t','A1','A2','A3','B1','B2','B3')[k],event=z+1,seconds=u,central_phase=rho+3,digital=int(np.floor(100*rho+.5))+300))
    tab=[]
    for idx in range(steps):
        j=idx+4
        windows=[[tuple(tuple((k,w) for k,w in a if k<=j) for a in row) for row in br] for br in J]
        plain=[[tuple(tuple(w for k,w in a) for a in row) for row in br] for br in windows]
        tab.append(dict(method=n,tick=j,mean_O_s=t[:,0,idx].mean(),mean_S_s=t[:,1,idx].mean(),shift_D_minus_O_us=clock[idx],W1_D_vs_O_us=w1[idx],TV= tvdiff(*windows),TV_plain=tvdiff(*plain),paired_different=sum(a!=b0 for a,b0 in zip(*windows)),common_words=len(set(windows[0])&set(windows[1]))))
    o.update(first_tv=next((q['tick'] for q in tab if q['TV']>0),None),TV4=tab[0]['TV'],first_no_common=next((q['tick'] for q in tab if q['common_words']==0),None))
    if n=='run_15.625':
        write('all_ticks.csv',times)
        write('pairs.csv',[dict(row=i,launch_A=launch[i,10],X0=launch[i,0],V0=launch[i,8],X3=y[i,0],V3=y[i,8],
              energy=orig[i,0],momentum=orig[i,1],O_W=orig[i,2],S_W=ss[i,2],B1_O_s=use[i,0,4,0],B1_S_s=use[i,1,4,0],B1_us=dt[i,4],A1_us=dt[i,1],center4_us=dt[i,0],A_code_orig=AC[i,0],A_code_swap=AC[i,1],A_phase_orig=A[i,0]+3,A_phase_swap=A[i,1]+3,t67_ms=(t[i,1,-1]-t[i,0,-1])*1e3) for i in range(32)])
        write('past.csv',[dict(row=i,channel=k,index=j+1,time=u,phase=rr,code=int(np.floor(100*rr+.5))) for i,e in enumerate(pre) for k,(ch,ph) in enumerate(zip(e,phases(e))) for j,(u,rr) in enumerate(zip(ch,ph))])
    return o,tab
stats=[];tabs=[]
for n in ['run_250','run_125','run_62.5','run_31.25','run_15.625','adaptive_62.5','adaptive_15.625']:
    if (dest/(n+'.npz')).exists():
        o,ta=study(n);stats.append(o);tabs+=ta
        print(n,o['power_uW'],o['t4_us'],o['t8_us'],o['first_no_common'],o['last_shift_us'],o['Aflips'],o['TV4'])
write('comparison.csv',stats)
write('clock.csv',tabs)
