"""Numerical comparisons and internal controls. Python 3.12, stdlib only."""
import csv,json,math,sys
from pathlib import Path
def rows(path):
    with open(path) as f: return list(csv.DictReader(f))
def read(p):return json.loads(Path(p).read_text())
def write(path,t):
    with open(path,'w') as f:
        w=csv.DictWriter(f,fieldnames=t[0].keys())
        w.writeheader();w.writerows(t)
tols=read('plan.json')['tolerances']
comps=[]
def add(kind,key,metric,a,b,tol,comment):
    a,b=float(a),float(b)
    assert math.isfinite(a) and math.isfinite(b)
    comps.append(dict(suite=kind,key=key,metric=metric,reference=a,new=b,abs_diff=abs(a-b),relative_diff=abs(a-b)/abs(a) if a!=0 else '',absolute_tolerance=tol,
                      status=('pass' if abs(a-b)<=tol else 'fail') if tol is not None else 'diagnostic',comparison=comment))
def pairs(path):
    return {(r['case'],float(r['omega_b'])):r for r in rows(path)}
p=Path('results')
ar=Path('original/bbn_158kev/results')
ac=Path('original/cmb_sixfit/results')
ref={r['case']:r for r in rows(ar/'results.csv')}
fine_only='--all-tabulated' in sys.argv
dest=Path('tabulated') if fine_only else p
fresh={r['case']:r for r in rows(dest/'results.csv')}
assert len(fresh)==7 and fresh.keys()==ref.keys()
for lab,rr in ref.items():
    for field in ['N_eff','delta_N_eff',*[f'{solver}_{obs}' for solver in ['LINX','PRIMAT_matched','PRIMAT_native'] for obs in ['Yp','D_H']]]:
        tol=tols['N_eff' if field.endswith('N_eff') else 'Yp' if field.endswith('Yp') else 'D_H']
        add('BBN',lab,field,rr[field],fresh[lab][field],tol,'original bbn_158kev/results/results.csv vs fresh')
    for obs in ['Yp','D_H']:
        for other in ['PRIMAT_matched','PRIMAT_native']:
            add('nuclear',lab,obs,fresh[lab]['LINX_'+obs],fresh[lab][other+'_'+obs],None,'LINX vs '+other)
    add('thermal',lab,'N_eff',fresh[lab]['N_eff'],read('validation/tabulated.json')[lab]['Ntotal'],5e-6,'PR266 collect.py tolerance for tabulated plasma')
for fname,count in [('bbn.csv',36),('bbn_at_fits.csv',6)]:
    tab=pairs(ac/fname)
    new=pairs(p/fname)
    assert len(tab)==count and len(new)==(36 if count==36 else 12)
    for (lab,ob),r in tab.items():
        for obs in ['Yp','D_H']:
            add('LINX-grid' if count==36 else 'LINX-direct',(lab,ob),obs,r[obs],new[lab,ob][obs],tols[obs],'original cmb_sixfit/results/'+fname+' vs fresh')
    if fname=='bbn.csv' and Path('archived/bbn.csv').exists() and (p/'bbn.csv').read_bytes() != Path('archived/bbn.csv').read_bytes():
        old=pairs('archived/bbn.csv')
        assert len(old)==36
        for (lab,ob),r in tab.items():
            for obs in ['Yp','D_H']:
                add('LINX-archive',(lab,ob),obs,r[obs],old[lab,ob][obs],tols[obs],'rerun on archived histories')
fits=[]
for r in rows(ac/'profile_minima.csv'):
    lab,ob=r['case'],float(r['omega_b'])
    d=pairs(p/'bbn_at_fits.csv')[lab,ob]
    add('profile', (lab,ob),'Yp',r['Yp'],d['Yp'],None,'profile interpolation vs direct LINX')
    fits.append(dict(data=r['data'],CLASS_grid=r['CLASS_grid'],case=lab,omega_b=ob,Yp_interpolated=r['Yp'],
                     Yp_direct=d['Yp'],D_H_direct=d['D_H'],Yp_difference=float(d['Yp'])-float(r['Yp']),N_eff=fresh[lab]['N_eff']))
write(dest/'at_profiles.csv',fits)
scale={(r['case'],float(r['F'])):r for r in rows(p/'scale.csv')}
assert len(scale)==7
for lab,F,target in [('B',.95,('A',1.)),('B',0.,('A',0.))]:
    for key in ['R','N_eff','LINX_Yp','LINX_D_H']:
        add('pulse',(lab,F),key,scale[target][key],scale[lab,F][key],2e-14,'equal energies on 4096-node solver')
for lab,F,primary in [('A',0.,'control_control'),('A',1.,'pulse_A'),('B',1.,'pulse_B')]:
    for key,t in [('N_eff','N_eff'),('LINX_Yp','Yp'),('LINX_D_H','D_H')]:
        add('refinement',primary,key,(ref if fine_only else fresh)[primary][key],scale[lab,F][key],tols[t],'4096-node plasma vs '+('archive' if fine_only else 'primary run'))
for head in ('control_control','pulse_A','pulse_B','half_A','half_B','equal_B','dust_A','dust_B','radiation_A','radiation_B'):
    t=Path('tabulated')
    native=read(t/(head+'.native.json'));j=read(t/(head+'.json'))
    add('native-check',head,'N_eff',j['N_eff_rad'],native['Neff'],1e-8,'common-background Neff')
    add('native-yields',head,'Yp',j['LINX']['Yp'],native['YPBBN'],None,'native PRIMAT vs LINX 4096-node thermal')
    add('native-yields',head,'D_H',j['LINX']['D_H'],native['DoH'],None,'native PRIMAT vs LINX 4096-node thermal')
for suffix in ('.csv','_weak.csv','.native.json'):
    assert (Path('tabulated')/('pulse_A'+suffix)).read_bytes()==(Path('tabulated')/('equal_B'+suffix)).read_bytes()
for r in rows(p/'independent.csv'):
    if float(r['T_MeV'])!=.158:continue
    lab,F=r['case'],float(r['F'])
    rr=scale[lab,F]
    for field in ['N_eff','delta_N_eff']:
        add('independent',(lab,F,int(r['nodes'])),field,rr[field],r[field],tols['N_eff'],'native LINX vs LSODA, Fermi integral')
assert len(rows(p/'threshold.csv'))==8
assert len(rows(p/'independent.csv'))==20
write('tabulated/comparison.csv' if fine_only else 'comparison.csv',comps)
for suite in sorted({r['suite'] for r in comps}):
    suite_rows=[r for r in comps if r['suite']==suite]
    print(suite,len(suite_rows),{obs:max(r['abs_diff'] for r in suite_rows if r['metric']==obs) for obs in sorted({r['metric'] for r in suite_rows})})
failures=[r for r in comps if r['status']=='fail']
print('failures',len(failures));assert not failures,failures
