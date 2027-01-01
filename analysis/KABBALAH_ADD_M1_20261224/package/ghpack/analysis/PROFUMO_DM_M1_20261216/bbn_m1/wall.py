"""R135 P5/P7/P8 diagnostic. No fit to measured abundances."""
from pathlib import Path
import sys, json, csv, math, copy, hashlib, argparse
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0,'inputs')
from r135 import history as h, pockets, neutrino_rates as nr
from r135.nucleation import FrictionWall
from r135.common import HBAR_MEV_S as hb, HBARC_MEV_CM as hc
inp=Path('inputs/extensions_reference/p7_bbn_control')
out=Path('out')
out.mkdir(exist_ok=True)
base=json.loads((inp/'P7_inputs.json').read_text())
for file,(sha,url) in json.loads(Path('inputs/source.json').read_text()).items():
    raw=(Path('inputs')/file).read_bytes()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==sha
def save(name,rows):
    with (out/name).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
def report(name,doc):
    (out/(name+'.json')).write_text(json.dumps(doc,indent=2,allow_nan=False,default=float)+'\n')
    print(name,doc,flush=True)
class Dilated:
    # Independent pressure equation for a changed material.
    # The dissipative stress is eta*v/sqrt(s^2-v^2) on |v|<s.
    # This extension of the law is NOT the original constant-eta model.
    def __init__(self,original,s):
        self.o=original
        self.s=s
        self.spec=dict(original=original.spec,scale=s,law='eta*v/sqrt(scale**2-v**2), scaled kappa')
    def steady_speed(self,T,p,L):
        s=self.s
        eta=self.o.eta
        k=self.o.kappa*s
        def R(v):
            return eta*v/math.sqrt(s*s-v*v)+L*L*v/(k*self.o.Tref)-p
        v=brentq(R,0,s*(1-1.e-12),xtol=1.e-15)
        Tf=T+L*v/k
        assert v<self.o.max_v and self.o.minimum<=T<=self.o.maximum
        assert self.o.minimum<=Tf<=self.o.maximum and abs(Tf-T)<=self.o.max_delta*self.o.Tref
        return dict(v=v,T_front_MeV=Tf,heat_balance_residual_MeV4=k*(Tf-T)-L*v)
def model(tag):
    cfg=copy.deepcopy(base)
    if tag in ('scaled','constants'):
        cfg[2]['prefactor_MeV4']=[8*x for x in cfg[2]['prefactor_MeV4']]
        cfg[2]['prefactor_source']='diagnostic factor eight'
    if tag=='constants':
        cfg[3]['friction_MeV4']*=2
        cfg[3]['conductivity_MeV3']/=2
    if tag=='less_heat':
        cfg[3]['conductivity_MeV3']/=2
    m=h.CoupledModel(*cfg)
    if tag in ('scaled','speed_only'):
        m.wall=Dilated(m.wall,.5)
    return m
def rel(x,y):
    return float(np.max(np.abs(np.array(x)-np.array(y))/np.maximum(1.e-35,np.abs(x))))
def delta(x,y):
    return float(np.max(np.abs(np.subtract(x,y))))
def native(tag):
    m=model(tag)
    rows,meta=m.solve('00')
    r=h._payload(rows)
    summ=h.summarize(rows,meta)
    if tag=='base':
        original=json.loads((inp/'P7_summary.json').read_text())
        assert all(abs(summ['events'][f]['time_s']-st['time_s'])<1e-5 for f,st in original['events'].items())
    weak=nr.weak_rates_from_history(r)
    sub={k:np.array(r[k]) for k in ('time_s','H_s_inv','T_X_MeV','T_gamma_MeV','scale_factor','n_b_cm3','wall_speed','wall_temperature_MeV','phase_fraction','rho_extra_MeV4')}
    sub.update({k:np.asarray(weak[k]) for k in ('lambda_n_to_p_s_inv','lambda_p_to_n_s_inv','quadrature_abs_error_s_inv')})
    sub['quadrature_abs_error_s_inv']=np.array([max(r.values()) for r in weak['quadrature_abs_error_s_inv']])
    sub['energy_residual']=np.max(np.abs([z['balance_MeV4'] for z in rows]),axis=1)
    save('native_'+tag+'.csv',[dict(zip(sub,rw)) for rw in zip(*sub.values())])
    report('events_'+tag,dict(events=summ['events'],n=len(rows),max_energy_res=float(max(sub['energy_residual'])),weak_quad_max=max(sub['quadrature_abs_error_s_inv']),weak=weak['approximation']))
    return sub
def dense(tag,N=2048,tol=2e-11,method='DOP853'):
    m=model(tag)
    end=1.5
    s=solve_ivp(lambda t,y:m.evaluate(t,y,'00')[0],(0.,end),m.y0,dense_output=True,rtol=tol,atol=tol*1e-3,method=method,max_step=.02)
    assert s.success
    def sample(t):
        y=s.sol(t)
        _,r=m.evaluate(t,y,'00')
        area=4*math.pi*r['old_fraction']*max(0,y[9])/r['scale_factor']*m.H0
        return dict(time_s=t/m.H0, f=r['phase_fraction'],v=r['wall_speed'],temp=r['T_X_MeV'],Tfront=r['wall_temperature_MeV'],Tg=r['T_gamma_MeV'],H=r['H_s_inv'],a=r['scale_factor'],Gamma_MeV4=r['nucleation_rate_MeV4'],area_c_per_s=area,fdot=r['f_dot_s_inv'],I=r['I'],J0=y[7],J1=y[8],J2=y[9],J3=y[10])
    rows=[sample(t) for t in np.linspace(0,end,N+1)]
    def frac(t):return -math.expm1(-4*math.pi/3*s.sol(t)[10])
    roots=[dict(tag=tag,method=method,rtol=tol,target=x,**sample(brentq(lambda t:frac(t)-x,0,end,xtol=1e-14))) for x in (.1,.5,.9,.99)]
    return {k:np.asarray([r[k] for r in rows]) for k in rows[0]},roots,rows
def geom(data,step):
    x={k:d[::step] for k,d in data.items()}
    inp=dict(time_s=x['time_s'],scale_factor=x['a'],wall_speed=x['v'],nucleation_rate_cm3_s=x['Gamma_MeV4']/(hb*hc**3))
    sol=pockets.avrami_geometry(inp)
    return dict(n=len(x['time_s'])-1,df=delta(x['f'],1-sol['old_fraction']),dI=delta(x['I'],sol['I']),t50=np.interp(.5,x['f'],x['time_s']),t90=np.interp(.9,x['f'],x['time_s']),t99=np.interp(.99,x['f'],x['time_s']))
def main():
    arg=argparse.ArgumentParser()
    arg.add_argument('mode',choices=['native','dense'])
    mode=arg.parse_args().mode
    if mode=='native':
        a,b=map(native,('base','scaled'))
        err={k:rel(a[k],b[k]*(2 if k=='wall_speed' else 1)) if k!='phase_fraction' else delta(a[k],b[k]) for k in a if k not in ('quadrature_abs_error_s_inv','energy_residual')}
        report('native_comparison',err)
        assert max(err[k] for k in ('phase_fraction','H_s_inv','T_gamma_MeV'))<1e-6
    else:
        times=[];control=[]
        for tag in ('base','scaled','speed_only','constants','less_heat'):
            a,roots,rows=dense(tag)
            save('dense_'+tag+'.csv',rows)
            times+=roots
            if tag=='base':
                ref=a
                save('quadrature.csv',[geom(a,n) for n in (128,64,32,16,8,4,2,1)])
            if tag=='scaled':
                report('dense_diff',dict(f_abs=delta(ref['f'],a['f']),H_rel=rel(ref['H'],a['H']),Tg_rel=rel(ref['Tg'],a['Tg']),Tfront_rel=rel(ref['Tfront'],a['Tfront']),speed_abs=delta(.5*ref['v'],a['v']),area_abs=delta(2*ref['area_c_per_s'],a['area_c_per_s'])))
            control.append(dict(tag=tag,t50=roots[1]['time_s'],t90=roots[2]['time_s'],t99=roots[3]['time_s'],v50=roots[1]['v'],area50=roots[1]['area_c_per_s'],dH_rel=rel(ref['H'],a['H']),dTg_rel=rel(ref['Tg'],a['Tg']),df=delta(ref['f'],a['f'])))
            print(control[-1],flush=True)
        for tol,method in [(2e-7,'DOP853'),(2e-9,'DOP853'),(2e-10,'RK45')]:
            times+=dense('base',32,tol,method)[1]
        save('crossings.csv',times)
        save('controls.csv',control)
if __name__=='__main__':main()
