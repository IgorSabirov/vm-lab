"""Audit primary scalar outputs, input identities, and the fresh BBN → CLASS link.
Usage: python code/check.py /path/to/reproduced-tree [optional-output-csv]
No calculations are re-launched and no frozen files are overwritten.
"""
from pathlib import Path
import hashlib,csv,sys,json,math
import numpy as np
from scipy.interpolate import PchipInterpolator
A=Path(__file__).resolve().parents[1]
base=Path(sys.argv[1]).resolve()
r=base/'runs'
b=base/'bbn/results'
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def text(p):return json.loads(p.read_text())
def index(p):return {row['case']:row for row in read(p)}
def same(a,b):return a.read_bytes()==b.read_bytes()
parsed=text(A/'sources.json')
for row in parsed['inputs']+text(A/'inputs/jacobians.json'):
    raw=(A/'inputs'/row['path']).read_bytes()
    assert hashlib.sha1(b'blob %d\0'%len(raw)+raw).hexdigest()==row['sha'],row['path']
assert same(r/'cuts.json',A/'inputs/arrighi_open_escape_results.json')
count=text(r/'cuts.json')['total_over_cuts']
assert count=={'A':76,'B':80}
rows=[]
def add(tag,key,q,original,value,tol,kind='replay'):
    a=float(original);v=float(value)
    assert math.isfinite(a) and math.isfinite(v)
    rows.append(dict(claim=tag,key=key,quantity=q,ref=a,new=v,signed_delta=v-a,abs_delta=abs(v-a),
                     rel_abs_delta=abs(v-a)/abs(a) if a else '',atol=tol,
                     status=('pass' if abs(v-a)<=tol else 'fail') if tol is not None else 'diagnostic',kind=kind))
p0=A/'inputs/bbn_158kev/results'
main=index(b/'results.csv');ref=index(p0/'results.csv')
assert len(ref)==7 and {'control_control','pulse_A','pulse_B'}<=set(main)
for k in ('control_control','pulse_A','pulse_B'):
    item=ref[k]
    for q,tol in [('N_eff',1e-5),('delta_N_eff',1e-5),('LINX_Yp',5e-6),('LINX_D_H',1e-9),('PRIMAT_native_Yp',5e-6),('PRIMAT_native_D_H',1e-9),('PRIMAT_matched_Yp',5e-6),('PRIMAT_matched_D_H',1e-9)]:
        add('BBN',k,q,item[q],main[k][q],tol)
    for q in ['Yp','D_H']:
        add('networks',k,q,main[k]['LINX_'+q],main[k]['PRIMAT_native_'+q],None,'native_vs_LINX')
for case in ('A','B'):
    add('release',case,'rho_dr/rho_gamma',count[case]/(24*24),index(b/'release.csv')['pulse_'+case]['rho_dr_plus_over_gamma'],1e-13)
    independent=next(q for q in read(b/'independent.csv') if int(q['nodes'])==3072 and q['case']==case and float(q['T_MeV'])==.158 and float(q['F'])==1)
    other=next(q for q in read(r/'scan/temperature.csv') if float(q['T_keV'])==158)
    add('thermal',case,'delta_N_eff',independent['delta_N_eff'],other['delta_Neff_'+case],1e-5,'two_integrators')
    add('thermal',case,'F_crit',independent['F_at_0.30'],other['F_'+case+'_crit'],None,'two_integrators')
    add('thermal',case,'delta_N_eff',main['pulse_'+case]['delta_N_eff'],other['delta_Neff_'+case],1e-5,'refinement')
for case,item in index(r/'bbn_input.csv').items():
    for q in ('N_eff','LINX_Yp'):add('handoff',case,q,main[case][q],item[q],0)
    y=float(item['LINX_Yp']);he=4.0026032541*y/4
    for path in ['fixed','angle']:
        opts=dict(map(str.strip,s.split('=',1)) for s in (r/path/(case+'.ini')).read_text().splitlines())
        add('CLASS_input',path+'/'+case,'YHe',he/(he+1.00782503223*(1-y)),opts['YHe'],1e-15)
        add('CLASS_input',path+'/'+case,'N_ur',item['N_eff'],opts['N_ur'],0)
        assert int(opts['l_max_scalars'])==8200
profiles=read(A/'inputs/cmb_sixfit/results/profile_minima.csv')
grid=read(b/'bbn.csv');direct=read(b/'bbn_at_fits.csv')
assert len(grid)==36 and len(direct)==12
for rec in read(A/'inputs/cmb_sixfit/results/bbn.csv'):
    key=rec['case']+'/'+rec['omega_b']
    u=next(q for q in grid if q['case']==rec['case'] and float(q['omega_b'])==float(rec['omega_b']))
    for fld,tol in [('Yp',5e-6),('D_H',1e-9)]:add('knots',key,fld,rec[fld],u[fld],tol)
stats=read(r/'likelihood/likelihood.csv')
assert len(stats)==12 and text(r/'likelihood/summary.json')['complete']
for row in profiles:
    name=row['case']
    key=name+('_lowee_' if 'SimAll' in row['data'] else '_noee_')+row['CLASS_grid']
    t=next(q for q in stats if q['key']==key)
    assert int(t['ell_max'])==8200
    spec=r/'replay'/key/'cl_lensed.dat'
    assert t['spectrum_sha256']==hashlib.sha256(spec.read_bytes()).hexdigest()
    assert text(spec.parent/'run.json')['exit']==0
    for q,z,tol in [('sum','sum',.01),('delta_chi2','delta_chi2',.01),('DM_over_rd','DESI_DM_over_rd',1e-4),('DH_over_rd','DESI_DH_over_rd',1e-4)]:
        add('CMB',key,q,row[z],t[q],tol)
    add('likelihood',key,'max_abs_difference',0,t['max_abs_loglike_difference'],1e-8,'direct')
    u=[q for q in grid if q['case']==name]
    interp=PchipInterpolator([float(q['omega_b']) for q in u],[float(q['Yp']) for q in u])
    wb=float(row['omega_b'])
    y=next(q for q in direct if q['case']==name and float(q['omega_b'])==wb)
    add('grid_to_CMB',key,'Yp',row['Yp'],interp(wb),5e-6,'fresh_PCHIP')
    add('grid_to_CMB',key,'Neff',row['Neff'],main[name]['N_eff'],1e-5,'fresh_background')
    add('grid_to_CMB',key,'Yp',row['Yp'],y['Yp'],5e-6,'direct_BBN')
for t in read(r/'fixed_stats/comparison.csv'):
    fld=t['quantity'];tol=1e-4 if fld in ('rd_Mpc','H0') else .01
    add('fixed',t['mode']+'/'+t['case'],fld,t['archived'],t['replayed'],tol)
for k,v in text(r/'response/matched.json').items():
    add('equal_energy','A_1_vs_B_0.95',k,0,v,1e-9,'control')
g=read(r/'grid/compare.csv')
assert len(g)==9
for lab in ['pulse_A','pulse_B']:
    z={x['grid']:float(x['delta_chi2']) for x in g if x['case']==lab}
    for k in ['archive','finer']:add('grid',lab+'/'+k,'delta_chi2',z['fine'],z[k],None,'same_parameters')
for key,rec in ref.items():
    v=text(base/'bbn/validation/tabulated.json')[key]
    add('plasma',key,'N_eff',rec['N_eff'],v['Ntotal'],1e-5,'4096_nodes')
    if (base/'primat/archived/values.csv').exists():
        for t in read(base/'primat/archived/values.csv'):
            if t['case']==key:
                for h,k,tol in [('YPBBN','PRIMAT_native_Yp',5e-6),('DoH','PRIMAT_native_D_H',1e-9)]:
                    add('PRIMAT',key+'/'+t['rate_grid_npts'],h,rec[k],t[h],tol if t['rate_grid_npts']=='1000' else None,'rates')
amp=r/'amplitudes'
a=read(amp/'amplitudes.csv')
assert len(a)==9 and len(text(amp/'calls.json'))==12 and all(t['exit']==0 for t in text(amp/'calls.json'))
for row in a:
    spec=next((amp/row['test']).glob(row['case']+'*cl_lensed.dat'))
    assert row['sha256']==hashlib.sha256(spec.read_bytes()).hexdigest()
    source=next(t for t in read(b/'scale.csv') if t['case']==('B' if row['case']=='pulse_B' else 'A') and float(t['F'])==float(row['F']))
    for fld in ('N_eff','LINX_Yp','R'):
        add('variable_F',row['test']+'/'+row['case'],fld,source[fld],row[fld],0,'handoff')
    m=next(z for z in read(r/'response/geometry.csv') if float(z['R'])==float(source['R']))
    for fld in ('H0','rd_Mpc'):
        add('variable_F',row['test']+'/'+row['case'],fld,m[fld],row[fld],1e-4,'geometry')
k=amp/'equal'
aa,bb=[np.loadtxt(next(k.glob('pulse_'+lab+'*cl_lensed.dat'))) for lab in ['A','B']]
assert np.array_equal(aa[:,0],np.arange(2,8201))
add('equal_spectra','A1_B095','max_abs',0,np.max(abs(aa-bb)),0,'control')
add('equal_spectra','A1_B095','chi2',a[-2]['delta_chi2_CMB_Lya'],a[-1]['delta_chi2_CMB_Lya'],1e-9,'control')
for k in ['control_control','pulse_A','pulse_B']:
    assert same(b/(k+'.csv'),base/'bbn/original/bbn_158kev/histories'/(k+'.csv'))
if len(sys.argv)>2:
    with open(sys.argv[2],'x') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
for tag in sorted({a['claim'] for a in rows}):
    group=[row for row in rows if row['claim']==tag]
    print(tag,len(group),'fail',sum(u['status']=='fail' for u in group),'max_abs_by_quantity',
        {q:max(u['abs_delta'] for u in group if u['quantity']==q) for q in sorted({u['quantity'] for u in group})})
failed=[x for x in rows if x['status']=='fail']
print('rows:',len(rows),'failed:',len(failed))
if failed: print(failed[:4]);raise SystemExit(1)
