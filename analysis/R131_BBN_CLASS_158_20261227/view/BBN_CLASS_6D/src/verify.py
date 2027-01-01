"""Verify the saved study offline using Python >=3.10. No package imports."""
from pathlib import Path
import json,hashlib,csv,math,sys,collections,struct
base=Path(__file__).resolve().parents[1]
o=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else base/'out'
def rows(p):return list(csv.DictReader(p.open()))
def status(p):return json.loads(p.read_text())
def eq(a,b,z=1e-7):assert abs(float(a)-float(b))<z,(a,b,z)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def valid(p):
    d=status(p/'done.json')
    assert d['key']==p.name and d['exit']==0 and d['grid']=='fine'
    par=d['params']
    assert par['l_max_scalars']==8200 and par['lensing']=='yes' and par['N_ncdm']==0 and par['l_logstep']==1.06
    eq(par['N_ur'],neff[d['case']],1e-13)
    assert hashlib.sha256(json.dumps(par,sort_keys=True).encode()).hexdigest()[:20]==p.name
    assert sha(next(p.glob('cl_*cl_lensed.dat')))==d['lensed_sha256']
    assert (p/'bins.npy').stat().st_size>=905*8
    return d
neff={r['case']:r['N_eff'] for r in rows(base/'data/bbn_input.csv')}
R={r['case']:r['rho_dr_plus_over_gamma'] for r in rows(base/'data/release.csv')}
eq(R['pulse_A'],19/144,1e-14);eq(R['pulse_B'],20/144,1e-14)
fits=rows(o/'summary/fits.csv');trial=rows(o/'summary/steps.csv')
diagnostics=rows(o/'summary/diagnostics.csv')
pool={r['key']:r for r in rows(o/'summary/pool.csv')}
direct={r['key']:r for r in rows(o/'direct.csv')}
allruns={p.name:valid(p) for p in (o/'runs').iterdir() if p.is_dir()}
assert len(fits)==6 and len(neff)==3
assert set(pool)==set(direct)==set(allruns)
for key,r in pool.items():
    d=direct[key]
    assert d['passed']=='True' and float(d['max_abs_chi2_error'])<1e-7 and float(d['max_abs_bin_error'])<1e-7
    for x,y in [('sum','noee'),('with_simall','lowee'),('lowE_step','step'),('lowE_smooth','lowE'),('Planck','Planck'),('ACT','ACT'),('DESI','DESI')]:eq(r[x],d[y])
    p=allruns[key]['params']
    for x,y in [('omega_b','omega_b'),('omega_c','omega_cdm'),('H0','H0'),('n_s','n_s'),('tau','tau_reio'),('YHe','YHe')]:eq(r[x],p[y],1e-12)
    eq(r['ln_1e10_As'],math.log(p['A_s']*1e10),1e-12)
for r in trial:
    assert r['rank']=='6'
    d=direct[r['key']]
    eq(r['chi2'],d[r['mode']])
    assert (float(r['measured_gain'])>1e-10)==bool(int(r['accept']))
for m in ('noee','lowee'):
    rr={r['case']:r for r in fits if r['mode']==m}
    assert set(rr)==set(neff)
    bg=rr['control_control']
    for c,r in rr.items():
        key=r['key']
        assert direct[key]['case']==c
        eq(r['sum'],min(float(q[m]) for q in direct.values() if q['case']==c))
        eq(r['sum'],direct[key][m])
        eq(r['delta_sum'],float(r['sum'])-float(bg['sum']))
        eq(r['sum'],sum(float(r[k]) for k in ('Planck','ACT','DESI','lowE')))
        eq(r['delta_sum'],sum(float(r['delta_'+k]) for k in ('Planck','ACT','DESI','lowE')))
        eq(r['change_delta'],float(r['delta_sum'])-float(r['delta_prior']))
        assert float(r['gain'])>0
        tr=[q for q in trial if q['mode']==m and q['case']==c and q['branch']=='primary']
        assert len(tr)>=2 and any(int(q['accept']) for q in tr)
        init=status(o/'primary'/(c+'_'+m+'.json'))['start']
        for k in ['omega_b','omega_c','H0','n_s','tau','ln_1e10_As']:
            assert any(abs(float(v[k])-init[k])>1e-12 for v in [pool[q['key']] for q in tr if int(q['accept'])])
        print(c,m,key,'chi2',r['sum'],'delta',r['delta_sum'],'vs previous',r['change_delta'])
for d in diagnostics:assert d['rank']=='6' and float(d['smin'])>0
for r in rows(o/'summary/effect.csv'):
    eq(r['delta_delta'],float(r['delta_lowE_at_noee'])+float(r['relative_refit_change']))
    eq(r['refit_gain'],float(r['lowE_gain'])-float(r['loss_off_lowE']))
print('PASS: 6 profiles,',len(pool),'fresh CLASS spectra,',len(trial),'exact trials,',sum(int(r['accept']) for r in trial),'accepted')
print('Comparison with previous fit:',dict(collections.Counter(q['verdict'] for q in rows(o/'summary/comparison.csv'))))
linx=rows(o/'direct_bbn.csv')
assert len(linx)==7 and linx[0]['mode']=='reference'
for m in fits:
    q=next(a for a in linx if a['mode']==m['mode'] and a['case']==m['case'])
    assert q['key']==m['key']
    eq(q['omega_b'],m['omega_b'],1e-15)
    eq(q['Yp_interpolated'],m['Yp'],1e-13)
    eq(q['Yp_difference'],float(q['Yp_direct'])-float(m['Yp']),1e-14)
    assert abs(float(q['Yp_difference']))<5e-6 and float(q['D_H_direct'])>0.
print('Direct LINX checked at all six fitted densities. Max absolute Yp difference:',max(abs(float(r['Yp_difference'])) for r in linx[1:]))
extra=[r for r in diagnostics if r['branch']=='polish' and float(r['prediction_from_selected'])>.01]
if extra:
    tested=rows(o/'followup/test.csv')
    checked={r['key']:r for r in rows(o/'followup/check.csv')}
    assert len(extra)==len(tested)==len(checked)
    for t in tested:
        k=t['proposed_key']
        valid(o/'followup/runs'/k)
        s=next(r for r in extra if r['case']==t['case'] and r['mode']==t['mode'])
        eq(t['predicted_gain'],s['prediction_from_selected'])
        r=next(r for r in fits if r['case']==t['case'] and r['mode']==t['mode'])
        assert t['origin']==r['key'] and checked[k]['passed']=='True'
        eq(checked[k][t['mode']],t['chi_after'])
        eq(t['actual_gain'],float(r['sum'])-float(t['chi_after']))
        print(t['case'],t['mode'],'predicted',t['predicted_gain'],'actual',t['actual_gain'])
