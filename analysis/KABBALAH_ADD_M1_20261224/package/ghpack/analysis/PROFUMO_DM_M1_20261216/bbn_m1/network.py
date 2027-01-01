from wall import *
import ctypes as ct
import csv,os
spec=json.loads(Path('inputs/rates.json').read_text())
species=spec['rates']['species']
rlist=[]
for i,r in enumerate(spec['rates']['reactions']):
    assert len(r['T9'])==len(r['values'])==60
    row=[]
    for k in ('reactants','products'):
        assert 1<=sum(r[k].values())<=2
        row.extend([r[k].get(name,0) for name in species])
    row.extend(a[i] for a in spec['reverse_alpha_beta_gamma'])
    rlist.append(row+r['T9']+r['values'])
reactions=np.array(rlist,dtype=np.float64)
lib=ct.CDLL('./network_rhs.so')
arr=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
lib.net.argtypes=[ct.c_double,arr,arr,arr,ct.c_int,arr]
lib.net.restype=None
def fromcsv(path):
    return np.array([[float(r[k]) for k in ['time_s','T_gamma_MeV','n_b_cm3','lambda_n_to_p_s_inv','lambda_p_to_n_s_inv']] for r in csv.DictReader(open(path))]).T
def nuclear(data,tol,method='BDF'):
    data=data.copy(order='C')
    data[1:3]=np.log(data[1:3])
    assert np.all(np.diff(data[0])>0)
    def rhs(t,y):
        a=np.empty(8)
        lib.net(t,np.ascontiguousarray(y),a,data,data.shape[1],reactions)
        return a
    result=solve_ivp(rhs,[0,data[0,-1]],spec['initial_abundances'],method=method,rtol=tol,atol=tol*1.e-4,max_step=.06)
    if not result.success:raise RuntimeError(result.message)
    B=np.array([1,1,2,3,3,4,7,7])
    y=result.y[:,-1]
    return dict(tolerance=tol,solver=method,Yp=4*y[5],D_H=y[2]/y[1],baryon_error=max(abs(B@result.y-1)),steps=len(result.t))
def front(tag,ndiv=64):
    path=out/('front_'+tag+'.csv')
    if path.exists(): return fromcsv(path)
    m=model(tag)
    t=np.linspace(0,2*100/256,2*ndiv+1)
    sol=solve_ivp(lambda u,y:m.evaluate(u,y,'00')[0],(0,t[-1]),m.y0,method='DOP853',rtol=2.e-11,atol=2.e-14,max_step=.015,t_eval=t)
    assert sol.success
    rows=[]
    for u,y in zip(sol.t,sol.y.T):
        _,r=m.evaluate(u,y,'00')
        r.update(time_s=u/m.H0)
        rows.append(r)
    w=nr.weak_rates_from_history(h._payload(rows))
    small=[]
    for i,r in enumerate(rows):
        small.append(dict(time_s=r['time_s'],T_gamma_MeV=r['T_gamma_MeV'],n_b_cm3=r['n_b_cm3'],lambda_n_to_p_s_inv=w['lambda_n_to_p_s_inv'][i],lambda_p_to_n_s_inv=w['lambda_p_to_n_s_inv'][i],f=r['phase_fraction'],H_s_inv=r['H_s_inv'],v=r['wall_speed']))
    save(path.name,small)
    return fromcsv(path)
def go():
    results=[]
    raw=fromcsv(out/'native_base.csv')
    def calc(key,data,n,tol=3.e-10,method='BDF'):
        r=dict(tag=key,subdiv=n,**nuclear(data,tol,method))
        results.append(r)
        print(r,flush=True)
    calc('base',raw,1)
    calc('base',raw,1,3.e-11)
    calc('scaled',fromcsv(out/'native_scaled.csv'),1,3.e-11)
    print('archive',spec['linx']['Yp'],spec['linx']['D_H'],flush=True)
    prefix=front('base')
    def combine(n):
        return np.concatenate([prefix[:,:-1:64//n],raw[:,2:]],axis=1)
    for n in (2,4,8,16,32,64):
        calc('base',combine(n),n,3.e-11)
    calc('scaled',fromcsv(out/'native_scaled.csv'),1,1.e-10,'Radau')
    for n in (1,64):
        calc('base',raw if n==1 else combine(n),n,1.e-10,'Radau')
    # Hold one of the two interpolants fixed on the first two intervals.
    for kind in ('weak_only','thermo_only'):
        z=combine(64)
        for i in ((1,2) if kind=='weak_only' else (3,4)):
            a=raw[i]
            z[i]=np.exp(np.interp(z[0],raw[0],np.log(a))) if i<=2 else np.interp(z[0],raw[0],a)
        calc(kind,z,64,3.e-11)
    save('abundances.csv',results)
if __name__=='__main__': go()
