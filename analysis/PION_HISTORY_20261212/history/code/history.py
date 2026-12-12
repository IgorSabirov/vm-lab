"""Two ideal transverse pulse histories. mm, ns, MeV. pi- obtained by reflection."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad, solve_ivp
import sys,json,csv
C=299.792458
M=139.57039
P=344.
E=np.hypot(M,P)
def pulse(t,u):
    return u*np.sin(2*np.pi*t)**3
def energy(t,u):
    return np.hypot(E,pulse(t,u))
def integ(u,name):
    f={'x':lambda t:C*pulse(t,u)/energy(t,u),
       'z':lambda t:C*P/energy(t,u),
       'tau':lambda t:M/energy(t,u),
       'phase':lambda t:energy(t,u)}[name]
    return quad(f,0,1,epsabs=1e-12,epsrel=1e-13)[0]
def analytic():
    # Integral over one A, one B and the drift
    x,z,tau,phase=[sum(integ(u,key) for u in (3.,6.))+.5*integ(0.,key) for key in ('x','z','tau','phase')]
    return np.array([x,z,tau,phase])
def history(order,z0,h):
    state=np.array([0.,-z0,0.,0.,0.])
    series=[]
    for j,u in enumerate([3. if i=='A' else 6. for i in order]+[0.]):
        duration=1. if j<2 else .5
        t=np.linspace(0,duration,int(200*duration)+1)
        def rhs(t,y):
            e=np.hypot(E,y[2])
            a=2*np.pi*t
            return [C*y[2]/e,C*P/e,6*np.pi*u*np.sin(a)**2*np.cos(a),M/e,e]
        traj=solve_ivp(rhs,[0,duration],state,method='DOP853',rtol=4e-14,atol=2e-15,max_step=h,t_eval=t)
        assert traj.success
        series.append(np.column_stack([t+j,traj.y.T,pulse(t,u)])[int(j>0):])
        state=traj.y[:,-1]
    return np.vstack(series)
def incoming(last):
    px=last[3]
    plus=np.array([np.hypot(E,px),px,0.,P])
    return np.array([plus,plus*np.array([1.,-1.,-1.,-1.])])
if __name__=='__main__':
    dest=Path(sys.argv[1]);dest.mkdir(parents=True,exist_ok=False)
    x,z,tau,phase=analytic()
    controls=[];paths={}
    for order in ['AB','BA']:
        for h in [.04,.02,.01,.005]:
            y=history(order,z,h)
            end=y[-1]
            err=np.max(abs(y[:,3]-y[:,6]))
            controls.append([order,h,end[1],end[2],end[3],end[4]-tau,end[5]-phase,err])
            assert max(abs(end[1]),abs(end[2]),abs(end[3]),err)<1e-8
        paths[order]=y
        np.savetxt(dest/(order+'.csv'),y,delimiter=',',header='t_ns,x_mm,z_mm,px_MeVc,tau_ns,integral_Edt_MeVns,exact_px_MeVc',comments='')
    with (dest/'convergence.csv').open('w') as f:
        w=csv.writer(f);w.writerow('order step_ns end_x_mm end_z_mm end_px_MeVc tau_error_ns integral_error_MeVns px_maxerr_MeVc'.split());w.writerows(controls)
    a,b=paths.values()
    idx=np.argmax(np.hypot(a[:,1]-b[:,1],a[:,2]-b[:,2]))
    inputs={k:incoming(y[-1]).tolist() for k,y in paths.items()}
    dx=np.max(abs(a[:,1]-b[:,1]))
    report=dict(P=P,E=E,W=2*E,initial_z_plus_mm=-z,proper_time_ns=tau,energy_integral_MeVns=phase,
                px_at_025=[a[50,3],b[50,3]],max_delta_x_mm=dx,
                delta_x_at_half_mm=b[100,1]-a[100,1],max_delta_z_mm=max(abs(a[:,2]-b[:,2])),
                max_spatial_distance_mm=np.hypot(a[idx,1]-b[idx,1],a[idx,2]-b[idx,2]),
                max_delta_p_at_end=np.max(abs(incoming(a[-1])-incoming(b[-1]))),inputs=inputs)
    assert dx>.1 and report['max_delta_p_at_end']<1e-8
    (dest/'history.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)

