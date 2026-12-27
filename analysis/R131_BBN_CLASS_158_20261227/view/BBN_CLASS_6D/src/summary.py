"""Collate the real likelihoods from *all* new accepted and rejected trials."""
from polish import *
from collections import Counter
def dump(p,rows):
    with p.open('x',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)
def read(p):return list(csv.DictReader(p.open()))
def summary(dest,labels=('primary','secondary','polish')):
    dest.mkdir(exist_ok=False,parents=True)
    rec=read(base/'data/profile_minima.csv')
    rows=[];traces=[];comparisons=[];numerics=[];pool=[]
    for c in CASES:
        tags=getkeys(c,labels)
        for f in files(c,labels):
            t=json.loads(f.read_text())
            for a in t['steps']:
                traces.append(dict(case=c,mode=t['mode'],branch=t['label'],n=a['iteration']+1,key=a['proposal']['key'],
                    chi2=a['proposal']['sum'],previous=a['proposal']['sum']+a['exact_gain'],predicted_gain=a['predicted_gain'],
                    measured_gain=a['exact_gain'],fraction=a['fraction'],accept=int(a['accepted']),rank=a['rank'],
                    condition=a['singular_values'][0]/a['singular_values'][-1],max_shift=max(map(abs,a['predicted_step']))*a['fraction']))
        for key,tag in tags.items():
            x,v=fetch(key)
            assert np.all(x>=LO) and np.all(x<=HI)
            d=details(c,'noee',x,v)
            pool.append(dict(**d,source=tag,with_simall=d['sum']+d['lowE_smooth'],with_step=d['sum']+d['lowE_step']))
    dump(dest/'steps.csv',traces)
    dump(dest/'pool.csv',pool)
    assert all(r['rank']==6 for r in traces)
    for m in modes:
        for c in CASES:
            x,v,tag=best(c,m,labels)
            d=details(c,m,x,v)
            run=json.loads((out/'runs'/d['key']/'done.json').read_text())
            d['rd_Mpc']=run['rd_Mpc']
            t={label:json.loads((out/label/(c+'_'+m+'.json')).read_text()) for label in labels}
            p=t['primary'];s=t['secondary']
            q=next(r for r in rec if r['case']==c and ('SimAll' in r['data'])==(m=='lowee') and r['CLASS_grid']=='fine')
            assert d['sum']<=p['final']['sum']+1e-7
            assert abs(s['start']['sum']-float(q['sum']))<1e-4
            d.update(source=tag,initial=p['start']['sum'],gain=p['start']['sum']-d['sum'],
                primary=p['final']['sum'],primary_gap=p['final']['sum']-d['sum'],
                secondary_trial=s['steps'][0]['proposal']['sum'],prior=float(q['sum']),
                prior_shift=d['sum']-float(q['sum']),simall_step_total=d['sum']+(d['lowE_step']-d['lowE'] if m=='lowee' else 0.))
            for label in labels:
                z=t[label]
                J=np.load(out/label/(c+'_'+m+'.npz'))['J']
                _,model=modelstep(x,v,J,m,.75)
                numerics.append(dict(mode=m,case=c,branch=label,stop=z['stop'],nstep=len(z['steps']),
                    accepted=sum(a['accepted'] for a in z['steps']),first=z['start']['sum'],last=z['final']['sum'],
                    prediction_from_last=z['next_model']['predicted_gain'],prediction_from_selected=model['predicted_gain'],
                    rank=model['rank'],smin=model['singular_values'][-1],smax=model['singular_values'][0]))
            if c==CASES[0]:bg=d
            for nm in ('sum','prior','primary','secondary_trial','simall_step_total','Planck','ACT','DESI','lowE','H0','tau'):
                d['delta_'+nm]=d[nm]-bg[nm]
            d['change_delta']=d['delta_sum']-d['delta_prior']
            for k,rk in [('sum','sum'),('delta_sum','delta_chi2'),('delta_simall_step_total','delta_chi2_lowE_step'),('omega_b','omega_b'),('omega_c','omega_c'),('n_s','n_s'),('tau','tau'),('H0','H0'),('ln_1e10_As','ln_1e10_As'),('yp2','yp2'),('Neff','Neff'),('Yp','Yp'),('DM_over_rd','DESI_DM_over_rd'),('DH_over_rd','DESI_DH_over_rd')]:
                ref=float(q[rk]);new=d[k];a=new-ref
                tol=.1 if k=='delta_sum' else (0 if k=='Neff' else None)
                comparisons.append(dict(case=c,mode=m,quantity=k,original=ref,new=new,change=a,abs_error=abs(a),
                    rel_abs=abs(a/ref) if ref else '',tolerance=tol,verdict='comparison' if tol is None else ('pass' if abs(a)<=tol else 'discrepancy')))
            rows.append(d)
    dump(dest/'fits.csv',rows);dump(dest/'diagnostics.csv',numerics);dump(dest/'comparison.csv',comparisons)
    pair=[]
    for c in CASES:
        a,b=[r for r in rows if r['case']==c]
        fixed=a['sum']+a['lowE_smooth']
        shift=b['sum']-fixed
        assert shift<=1e-7 and b['sum']-b['lowE']>=a['sum']-1e-7
        if c==CASES[0]:startEE=a['lowE_smooth'];comp=shift
        pair.append(dict(case=c,chi2_noee=a['sum'],chi2_with_EE_before_refit=fixed,chi2_with_EE_after_refit=b['sum'],
            change_tau=b['tau']-a['tau'],change_H0=b['H0']-a['H0'],loss_off_lowE=b['sum']-b['lowE']-a['sum'],
            lowE_gain=a['lowE_smooth']-b['lowE'],refit_gain=-shift,delta_lowE_at_noee=a['lowE_smooth']-startEE,
            relative_refit_change=shift-comp,delta_delta=b['delta_sum']-a['delta_sum']))
    dump(dest/'effect.csv',pair)
    for d in rows:print(d['mode'],d['case'],d['source'],'chi2 %.7f d %.7f d-ref %+.6f primary %+.6f H0 %.5f tau %.6f'%(d['sum'],d['delta_sum'],d['change_delta'],d['primary_gap'],d['H0'],d['tau']))
    for m in modes:
        _,a,b=[z for z in rows if z['mode']==m]
        print(m,'B-A',b['sum']-a['sum'],'prior',b['prior']-a['prior'])
    print(len(pool),'unique new spectra;',len(traces),'trials;',Counter(r['verdict'] for r in comparisons))
if __name__=='__main__':summary(Path(sys.argv[1]))
