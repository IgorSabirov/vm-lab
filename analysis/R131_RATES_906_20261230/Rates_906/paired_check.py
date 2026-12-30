"""Terminal yields, pulse and rate differences, transfer checks, optional PRIMAT replay.
Usage from ref/echo/base: python3 -B ../../../paired_check.py
"""
import csv, json, hashlib
import numpy as np
from paired_replay import SOURCE, DEST, SETS, A, SPECIES, observable

channels=('D_H','Yp','Li7_H_late')
engines=('linx','primat')
def save(name,rows):
    with (DEST/f'pair_{name}.csv').open('w',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0].keys()),lineterminator='\n')
        writer.writeheader();writer.writerows(rows)
def read(name):
    return json.loads((SOURCE/name).read_text())
def mass(yp):
    he=4.0026032541*(yp/4)
    return he/(he+1.00782503223*(1-yp))
def source_check():
    sha={p:h for h,p in [s.split('  ',1)for s in(SOURCE/'MANIFEST.sha256').read_text().splitlines()]}
    hits=0;sub=0
    for p,h in sha.items():
        path=SOURCE/p
        if not path.exists() and p.endswith('/plasma.npz'):
            path=SOURCE/'cases/baseline/plasma.npz'
            sub+=1
        if path.exists():
            assert hashlib.sha256(path.read_bytes()).hexdigest()==h,p
            hits+=1
    for rec in read('sources.json')['references']:
        if rec['local']:
            b=(SOURCE/rec['local']).read_bytes()
            assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==rec['git_blob'], rec['local']
    assert len(sha)==164 and hits==99 and sub==15
    return dict(indexed=len(sha),unique_local_paths=hits-sub,duplicate_plasma=sub)
def rowvec(x):
    return dict(zip(channels,x))
def mapping(x):
    return dict(zip(channels,x.tolist()))
def main():
    DEST.mkdir(exist_ok=True)
    report={'source_check':source_check()}
    s=read('SUMMARY.json')
    base=read('cases/baseline/canonical.json')
    rx=base['rates']['reactions']
    ids=[r['id'] for r in rx]
    rates=np.array([r['values']for r in rx])
    hb=base['history']
    t=np.array(hb['time_s']);T=np.array(hb['T_gamma_MeV'])
    outputs=[];replayed=[];by_case={};cls=[];pulses=[];derivs=[];domain=[]
    rp=DEST/'pair_replay.npz'
    max_mass=0;max_yield=0;max_rate=0;max_clock=0
    with np.load(SOURCE/'cases/baseline/rate_parameters.npz')as d:
        sigma=np.array([d[k]for k in ids]);abc=d['reverse_alpha_beta_gamma']
    report['sigma_ln_rate_node_range']={k:[float(np.log(sigma[ids.index(k)]).min()),float(np.log(sigma[ids.index(k)]).max())] for k in ('ddHe3n','ddtp')}
    for name,ref in SETS.items():
        arrays={};q0=np.zeros(len(rx))
        path=SOURCE/'cases'/name
        doc=read(path/'canonical.json')
        h=doc['history']
        if name!='extra':
            assert all(h[k]==hb[k]for k in ('scale_factor','T_gamma_MeV','T_nu_MeV','n_b_cm3'))
            tc=t
            if name.startswith(('early','late')):
                a,b,u=(.2,2.,.003) if name.startswith('early')else(.02,.2,.0055)
                if name.endswith('_half'):u*=.5
                ti,tf=np.exp(np.interp(np.log([b,a]),np.log(T[::-1]),np.log(t[::-1])))
                tc=t-u/(1+u)*np.clip(t-ti,0,tf-ti)
            max_clock=max(max_clock,np.max(abs(h['time_s']/tc-1)))
        tr=np.array(h['time_s'])
        assert np.all(np.diff(tr)>0)and np.allclose(np.gradient(np.log(h['scale_factor']),tr),h['H_s_inv'],rtol=5e-13,atol=0.)
        if 'dd' in name:
            branch,x=name.removeprefix('tight_').split('_')
            q0[ids.index(branch)]=float(x)
        with np.load(path/'rate_parameters.npz')as d:
            q=d['q']
            assert np.array_equal(q,q0) and np.array_equal(abc,d['reverse_alpha_beta_gamma'])
            assert np.array_equal(sigma,np.array([d[k]for k in ids]))
            vals=doc['rates']['reactions']
            assert all(v['T9']==r['T9'] and v['id']==r['id'] for v,r in zip(vals,rx))
            actual=np.array([v['values']for v in vals])
            max_rate=max(max_rate,np.max(abs(rates*sigma**q[:,None]-actual)/np.maximum(actual,1e-90)))
        for e in engines:
            with np.load(path/f'{e}.npz')as d:
                assert d['species'].tolist()==SPECIES
                ys=d['Y'];time=d['time_s']
                assert ys.shape==(384,8) and np.all(np.isfinite(ys))
                assert np.all(np.diff(time)>0)
                if e=='linx':tref=time
                else:assert np.array_equal(tref,time)
                arrays[e]=ys
                max_mass=max(max_mass,np.max(np.abs(ys@A-1)))
                y=ys[-1];x=observable(y)
                for k,f in dict(rowvec(x),YHe_CMB=mass(x[1]),He3_H_late=(y[3]+y[4])/y[1]).items():
                    max_yield=max(max_yield,abs(f/ref[e][k]-1))
        start,end=np.exp(np.interp(np.log(tref[[0,-1]]),np.log(tr),np.log(h['T_gamma_MeV'])))
        domain.append(dict(case=name,nt=len(tref),n_background=len(tr),t_start_s=tref[0],t_end_s=tref[-1],T_start_MeV=start,T_end_MeV=end,
                           T_background_last_MeV=h['T_gamma_MeV'][-1],max_initial_abs_delta=float(np.max(abs(arrays['primat'][0]-arrays['linx'][0])))))
        if rp.exists():
            with np.load(rp)as repl:
                val=repl[name];assert val.shape==arrays['primat'].shape
                replayed.append(abs(val-arrays['primat']))
        v=np.array([observable(arrays[e][-1]) for e in engines])
        by_case[name]=v
        for k,l,p in zip(channels,*v):
            assert abs((p/l-1)-ref['agreement'][k])<1e-14
            outputs.append(dict(case=name,channel=k,LINX=l,PRIMAT=p,PR_over_LX_log_ppm=1e6*np.log(p/l),
                         PR_over_LX_linear_ppm=1e6*(p/l-1),rtol=ref['rtol'],atol_LX=ref['atol_linx'],atol_PR=ref['atol_primat']))
    assert len(SETS)==17 and max_mass<1e-10 and max_yield<1e-13 and max_rate<1e-13 and max_clock<1e-13
    save('outputs',outputs)
    save('domain',domain)
    report.update(cases=len(SETS),mass_max_abs=max_mass,endpoint_rel_error=max_yield,tabulated_q_rel_error=max_rate,clock_rel_error=max_clock)
    if replayed:
        e=np.array(replayed)
        with (DEST/'pair_replay.csv').open() as f: records=list(csv.DictReader(f))
        report['replay']=dict(total=e.size,equal=int(np.sum(e==0)),max_abs=float(e.max()),same_nfev=sum(int(r['nfev'])==SETS[r['case']]['primat_nfev']for r in records))
    for w in ['early','early_half','late','late_half','extra','baseline_tight']:
        for k,l,p in zip(channels,*(by_case[w]/by_case['baseline'])):
            pulses.append(dict(case=w,channel=k,LX_pct=100*(l-1),PR_pct=100*(p-1),LX_log_ppm=1e6*np.log(l),
                           PR_log_ppm=1e6*np.log(p),PR_minus_LX_log_ppm=1e6*np.log(p/l)))
    for w,u in [('late','early'),('late_half','early_half')]:
        vs=by_case[w]/by_case[u];diff=(by_case[w]-by_case[u])/by_case['baseline']
        for j,k in enumerate(channels):
            l,p=vs[:,j]
            pulses.append(dict(case=w+'_minus_'+u,channel=k,LX_pct=100*diff[0,j],PR_pct=100*diff[1,j],LX_log_ppm=1e6*np.log(l),
                           PR_log_ppm=1e6*np.log(p),PR_minus_LX_log_ppm=1e6*np.log(p/l)))
    save('pulses',pulses)
    for branch,h in [('ddHe3n',.25),('ddHe3n',.125),('ddtp',.25),('ddtp',.125),('tight_ddtp',.125)]:
        plus,minus=[by_case[f'{branch}_{x:+}']for x in (h,-h)]
        slopes=np.log(plus/minus)/(2*h)
        for k,l,p in zip(channels,*slopes):
            if k!='Li7_H_late'and not branch.startswith('tight'):
                assert np.allclose([l,p],[s['DD'][f'{branch}_{h}'][e][k]for e in engines],rtol=0,atol=1e-14)
            derivs.append(dict(branch=branch,h=h,channel=k,LX=l,PR=p,PR_minus_LX_ppm_per_q=(p-l)*1e6,
                               PR_vs_LX_pct=100*(p/l-1),signed_symmetric_pct=200*(p-l)/(abs(l)+abs(p))))
    save('derivatives',derivs)
    if (DEST/'pair_refine.csv').exists():
        with (DEST/'pair_refine.csv').open()as f:
            rows=list(csv.DictReader(f))
        aux=[]
        for rtol in sorted({float(row['rtol'])for row in rows},reverse=True):
            across={r['case']:np.array([float(r['X_'+k])for k in ('D','Y','Li')])for r in rows if float(r['rtol'])==rtol}
            assert len(across)==8
            for branch in ('ddHe3n','ddtp'):
                for step in (.25,.125):
                    hi,lo=[across[f'{branch}_{m:+}']for m in (step,-step)]
                    for k,pr in zip(channels,np.log(hi/lo)/(2*step)):
                        orig=next(r for r in derivs if r['branch']==branch and r['h']==step and r['channel']==k)
                        tight=next((x for x in derivs if x['branch']=='tight_'+branch and x['h']==step and x['channel']==k),None)
                        aux.append(dict(branch=branch,rtol=rtol,h=step,channel=k,PR=pr,PR_vs_archived_LX_pct=100*(pr/orig['LX']-1),PR_vs_tight_LX_pct=100*(pr/tight['LX']-1)if tight else '',PR_minus_archived_PR_ppm_per_q=1e6*(pr-orig['PR']),PR_minus_archived_LX_ppm_per_q=1e6*(pr-orig['LX'])))
        save('refined_slopes',aux)
    for name in ('baseline','baseline_tight'):
        l,p=by_case[name]
        report[name]=mapping(1e6*np.log(p/l))
    for k in channels:
        row=max((r for r in outputs if r['channel']==k),key=lambda r:abs(r['PR_over_LX_log_ppm']))
        absrel=abs(row['PR_over_LX_linear_ppm'])
        threshold={'Yp':100.,'D_H':1000.}.get(k)
        report['max_'+k]=dict(case=row['case'],log_ppm=row['PR_over_LX_log_ppm'],abs_linear_ppm=absrel,pass_margin=threshold/absrel if threshold else None)
    natp=read('PRIMAT_NATIVE.json');natl=read('LINX_NATIVE.json')
    yn=natp['Y_final'];assert np.isclose(natp['Li7oH'],(yn['Li7']+yn['Be7'])/yn['p'],rtol=1e-12,atol=0.)
    native=np.array([[natl[k]for k in channels],[natp[k]for k in ('DoH','YPBBN','Li7oH')]])
    report['native_PR_over_LX_log_ppm']=mapping(1e6*np.log(native[1]/native[0]))
    with np.load(SOURCE/'cases/extra/plasma.npz')as d:
        g,n,z=[d[k][-1]for k in ('rho_gamma_MeV4','rho_one_nu_MeV4','rho_extra_MeV4')]
    rad=(7./8)*(4./11)**(4./3)
    eps=z/(g+3*n);eta=(1+eps)**(-.75)
    n_after=(3*n+z-eps*g)/((1+eps)*g*rad)
    n_before=(3*n+z)/(g*rad)
    omega=SETS['extra']['omega_b']*eta
    energy=((1+eps)*g*(1+n_after*rad)-(g+3*n+z))/(g+3*n+z)
    transfer=dict(heating=eps,target_residual=eps-.04,eta_CMB_over_eta_BBN=eta,N_pre=n_before,N_post=n_after,
                  omega_b_CLASS=omega,relative_energy_closure=energy)
    saved=read('LATE_TRANSFER.json')
    assert all(abs(x-saved[k])<1e-14 for k,x in transfer.items())
    assert (abs(eps-.04)<1e-10)==saved['target_within_1e_minus10']
    report['late_transfer']=transfer
    for name,expected in s['CLASS'].items():
        inp={line.split('=')[0].strip():line.split('=')[1].strip() for line in
             (SOURCE/'class'/name/'parameters.ini').read_text().splitlines() if '=' in line}
        if name=='primat_native':
            Y=natp['YPCMB'];neff=natp['Neff'];wb=natp['options']['Omegabh2']
        else:
            src='extra' if name=='compensated'else name
            Y=mass(by_case[src][0,1]);wb=SETS[src]['omega_b'];neff=SETS[src]['Neff']
            if name=='compensated':neff=n_after;wb=omega
        obs=dict(YHe=Y,N_ur=neff,omega_b=wb)
        assert all(abs(float(inp[k])-x)<1e-14 and abs(expected[k]-x)<1e-14 for k,x in obs.items())
        cls.append(dict(case=name,**obs,archived_TT_ell200=expected['TT_ell200']))
    save('class',cls)
    doc=json.dumps(report,indent=2,allow_nan=False)+'\n'
    (DEST/'pair_summary.json').write_text(doc)
    print(doc)
if __name__=='__main__':main()
