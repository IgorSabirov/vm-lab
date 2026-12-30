"""Unit conversions and interval checks on printed values. No network or BBN solver."""
from pathlib import Path
import csv
from math import log,log1p
import sys

base=Path(__file__).resolve().parent
def load(name):
    with (base/(name+'.csv')).open(encoding='utf-8') as f:return list(csv.DictReader(f))
def output(name,rows):
    dest=Path(sys.argv[1]) if len(sys.argv)>1 else base
    dest.mkdir(parents=True,exist_ok=True)
    with (dest/(name+'.csv')).open('w',encoding='utf-8',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def rad(s):
    return 0 if s in ('1','0') else .5*10**-len(s.split('.')[1])
def interval(s,shift=0,factor=1):
    r=rad(s)*factor;y=shift+float(s)*factor
    return y-r,y,y+r
def effect(L,R):
    return tuple(1e6*log(b/a)for a,b in zip(L[::-1],R))
def row(phys,left,right,c):
    a,b=values[phys,left],values[phys,right]
    col={'Y':'Yp','D':'D5','Li':'Li10'}[c]
    col2='d'+c+'_pct'
    out=dict(arxiv=a['arxiv'],table=a['table'],physics=phys,left=left,right=right,channel=c)
    e=effect(interval(a[col]),interval(b[col]))
    out.update(zip(['from_abund_min','from_abund','from_abund_max'],e))
    if a[col2] and b[col2]:
        z=effect(interval(a[col2],1,.01),interval(b[col2],1,.01))
        out.update(zip(['from_pct_min','from_pct','from_pct_max'],z))
        out['overlap']=int(max(e[0],z[0])<=min(e[2],z[2]))
    else:out.update(from_pct_min='',from_pct='',from_pct_max='',overlap='')
    return out
values={(r['physics'],r['mode']):r for r in load('abundances')}
pairs=[(s,'instant',a)for s,a in values if a!='instant']
for s in ['FP_full','FP_precise','FPV']:
    pairs.append((s,'mean','spectrum'))
    if s!='FP_precise':
        pairs+= [(s,'mean','electron'),(s,'electron','spectrum')]
pairs+=[('FPV','spectrum_NO','spectrum'),('FPV','mean_NO','mean')]
effects=[row(s,l,r,c)for s,l,r in pairs for c in ['D','Y','Li']]
output('log_ppm',effects)
frozen=[]
for r in load('frozen'):
    g=interval(r['z_gamma']);ze=interval(r['z_e']);zm=interval(r['z_mu']);zt=interval(r['z_tau'])
    ns=[sum((x[i]*(11/4)**(1/3)/g[2-i])**4 for x in [ze,zm,zt]) for i in range(3)]
    target=interval(r['Neff'])
    frozen.append(dict(arxiv=r['arxiv'],variant=r['variant'],Neff_min=ns[0],Neff=ns[1],Neff_max=ns[2],overlap=int(max(ns[0],target[0])<=min(ns[2],target[2])),drho_e_pct=100*(ze[1]**4-1),drho_mu_pct=100*(zm[1]**4-1),drho_tau_pct=100*(zt[1]**4-1)))
output('Neff_check',frozen)
assert len(values)==21 and len(effects)==75
print('rows',len(values),'log contrasts',len(effects),'inconsistent rounding',sum(x['overlap']==0 for x in effects),'Neff checks',sum(x['overlap'] for x in frozen),'/',len(frozen))
for src,dD in [('FP',2.45903/2.45014-1),('FPV',.00387)]:
    print('PDG 2026 Eq.24.2',src,'fractional shift / fractional uncertainty',dD/(.29/25.08))
