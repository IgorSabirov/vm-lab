from network import *
def prepare(tag):
    p=out/('full_'+tag+'.csv')
    if p.exists(): return p
    m=model(tag)
    tau=np.expm1(np.linspace(0,np.log(101.),1025));tau[-1]=100
    sol=solve_ivp(lambda t,y:m.evaluate(t,y,'00')[0],(0.,100.),m.y0,method='DOP853',t_eval=tau,rtol=3e-11,atol=3e-14,max_step=.16)
    assert sol.success and len(sol.t)==len(tau)
    rows=[]
    for t,y in zip(sol.t,sol.y.T):
        _,r=m.evaluate(t,y,'00')
        r.update(time_s=t/m.H0,area=4*np.pi*r['old_fraction']*max(0,y[9])/r['scale_factor']*m.H0,
                 budget=max(abs(r['scale_factor']**3*r['rho']-m.initial_energy-y[h.ENERGY]+y[h.WORK])))
        rows.append(r)
    weak=nr.weak_rates_from_history(h._payload(rows))
    small=[dict(time_s=r['time_s'],T_gamma_MeV=r['T_gamma_MeV'],n_b_cm3=r['n_b_cm3'],lambda_n_to_p_s_inv=weak['lambda_n_to_p_s_inv'][i],lambda_p_to_n_s_inv=weak['lambda_p_to_n_s_inv'][i],f=r['phase_fraction'],H_s_inv=r['H_s_inv'],v=r['wall_speed'],Tfront=r['wall_temperature_MeV'],T_X_MeV=r['T_X_MeV'],a=r['scale_factor'],area_c_per_s=r['area'],energy_err=r['budget']) for i,r in enumerate(rows)]
    save(p.name,small)
    return p
def run(tag):
    z=fromcsv(prepare(tag)); results=[]
    for step in (4,2,1):
        r=dict(tag=tag,points=z[:,::step].shape[1],**nuclear(z[:,::step],1.e-10,'BDF'))
        print(r,flush=True);results.append(r)
    if tag in ('base','scaled','less_heat'):
        r=dict(tag=tag,points=z.shape[1],**nuclear(z,1.e-10,'Radau'))
        print(r,flush=True);results.append(r)
    save('outputs_'+tag+'.csv',results)
if __name__=='__main__':run(sys.argv[1])
