"""Independent reduction of the saved Tail_906 outputs. No new network integration.
Usage: python audit/check.py source/Tail_906
"""
import csv
import math
import sys
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar

src = Path(sys.argv[1])
out = Path(__file__).resolve().parent
ppm = 'log-ppm'
primary = dict(q='3200',scheme='A',table='L')
rows = []
@lru_cache(None)
def read(fn):
    with (src / (fn + '.csv')).open() as f:
        return list(csv.DictReader(f))
def filt(fn, **keys):
    return [r for r in read(fn) if all(r[k]==v for k,v in keys.items())]
def get(fn, **keys):
    data=filt(fn, **keys)
    if len(data)!=1:
        raise ValueError((fn,keys,len(data)))
    return data[0]
def logratio(b,a):
    return 1e6 * math.log(float(b)/float(a))
def save(label,value,claim=None,unit=ppm,comment=''):
    # Test only consistency with a last-digit rounded statement. No physical error bar.
    err=tol=rel=''
    status='diagnostic'
    if claim is not None:
        err=abs(value-float(claim))
        rel=err/abs(float(claim)) if float(claim)!=0 else ''
        tol=0.5*10.0**(-len(claim.split('.')[1]) if '.' in claim else 0)
        status='rounded' if err<tol+1e-10 else 'discrepancy'
    rows.append([where,label,unit,value,claim,err,rel,tol,status,comment])
def observ(r):
    p,d,t,h,a,l,b=[float(r[k]) for k in ('proton','Dn','tn','He3','He4','Li7','Be7')]
    return dict(D=d/p,Y=4*a,Li=(l+b)/p,He3late=(h+t)/p,P=p,d=d,l=l+b,h=h+t)
def abundance(name,at='end',stage='on'):
    return get('results/abundances',name=name,mode='shape',at=at,stage=stage,**primary)
where='results/abundances + raw_switches'
tails={}
for name in ('H','QD'):
    base=observ(abundance(name,stage='off'))
    changed=observ(abundance(name))
    total=logratio(changed['Y'],base['Y'])
    cuts={'hot':total}
    for at in ('2000','1200','1000','800','600','400','300','200','150','122','100','first','80','64','46','30','20','end'):
        parts={k:observ(get('results/raw_switches',name=name,mode='shape',at=at,switch=k+'_only',**primary))['Y'] for k in ['hot','cold']}
        cuts[at]=.5*(logratio(parts['cold'],base['Y'])+logratio(changed['Y'],parts['hot']))
    tails[name]=cuts
    if name=='H':
        save('H.Y.all',total,'342.829')
        save('H.Y.above800',total-cuts['800'],'169.60')
        save('H.Y.800-200',cuts['800']-cuts['200'],'173.15')
        save('H.Y.below200',cuts['200'],'0.084')
        save('H.Y.200-150',cuts['200']-cuts['150'])
        save('H.Y.below150',cuts['150'])
        save('H.Y.below100',cuts['100'],'-0.011')
        save('H.Y.below_first',cuts['first'],'-0.003')
        for chan,num,ref_num,ref_tot,ref_den in [('D','d','77.58','193.36','60'),('Li','l',None,'210','55'),('He3late','h','-46.6','70.1',None)]:
            c=logratio(changed[num],base[num])
            den=logratio(base['P'],changed['P'])
            rat=logratio(changed[chan],base[chan])
            assert abs(c+den-rat)<1.e-7
            save('H.'+chan+'.numerator',c,ref_num,comment='He3late includes tritium' if chan=='He3late' else '')
            save('H.'+chan+'.ratio',rat,ref_tot)
            save('H.'+chan+'.denominator_share',100*den/rat,ref_den,'%')
        save('H.minus_log_H',den,'115.79')
    else:
        save('QD.Y.above800',total-cuts['800'],'170.48')
        save('QD.Y.below800',cuts['800'],'179.53')
diff={at:tails['H'][at]-tails['QD'][at] for at in tails['H']}
save('H-QD.Y.above800',diff['hot']-diff['800'],'-0.88')
save('H-QD.Y.800-200',diff['800']-diff['200'],'-6.29')
save('H-QD.Y.800-400',diff['800']-diff['400'])
save('H-QD.Y.below200',diff['200'])
save('H-QD.Y.share_800-400',100*(diff['800']-diff['400'])/diff['hot'],None,'%')
with (out/'window_check.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['hi_keV','lo_keV','H','QD','H-QD','archived_H-QD','absolute_error_log_ppm'])
    for r in filt('results/pair_windows',src='QD',dst='H'):
        a,b=r['high'],r['low']
        x,y=[tails[n][a]-tails[n][b] for n in ('H','QD')]
        err=abs(x-y-float(r['Y']))
        assert err<1.e-7
        w.writerow([a,b,x,y,x-y,r['Y'],err])
where='rv_pairs/cross_runs'
for a,b,c,refs in [('QD','H','D',('0.590','-0.019','0.571')),('QD','H','Y',('-7.129','-0.044','-7.173')),('QD','H','Li',('-9.897','-0.033','-9.929')),('MH','VQMH_neff','Y',('-0.0144','-0.00009',None))]:
    def signal(x,y):
        r=get(where,history=x,rates=y,channel=c,q='3200',scheme='A')
        return logratio(r['spec'],r['electron'])
    aa,ab,ba,bb=[signal(i,j) for i in (a,b) for j in (a,b)]
    history=(ba+bb-aa-ab)/2
    rates=(ab+bb-aa-ba)/2
    assert abs(history+rates-(bb-aa))<1.e-7
    for x,v,ref in zip(['history','tables','total'],[history,rates,bb-aa],refs):
        save(b+'-'+a+'.'+c+'.'+x,v,ref)
    if c=='Y' and b=='H':
        save('H-QD.Y.history_share',100*history/(bb-aa),'99.4','%')
where='results/flavors + Nu_906/results/weak_split'
for fn,left,right,refs in [('results/flavors','nu','bar',('-135.38','478.21')),('Nu_906/results/weak_split','sum','fraction',('-92','435'))]:
    r=get(fn,name='H',**(dict(q='3200',scheme='A') if left=='nu' else dict(mode='shape')))
    x,y=[float(r[k+'_Y']) for k in [left,right]]
    mixed=tails['H']['hot']-x-y
    assert abs(mixed-float(r['mix_Y' if left=='nu' else 'mixed_Y']))<1.e-6
    save('H.Y.'+left,x+mixed/2,refs[0])
    save('H.Y.'+right,y+mixed/2,refs[1])
where='Nu_906/results/network'
def network(name,stage):
    return get(where,name=name,stage=stage,tag='primary',**primary)
for stage,ref in [('id','83.99'),('spec',None)]:
    save('zero.Tmax.'+stage,float(network('zero',stage)['Tmax']),ref,'keV','F=0, placeholder event')
for n,ref in [('H','82.76'),('H_equal','83.05'),('MH','120.9')]:
    save(n+'.Tmax.spec',float(network(n,'spec')['Tmax']),ref,'keV')
save('MH.Tmin.spec',float(network('MH','spec')['Tmin']),'63.9','keV')
for std in ('selfid','id'):
    for stage,ref in [('electron','-37'),('spec','306')]:
        save('H.Y.'+stage+'-'+std,logratio(network('H',stage)['Y'],network('H',std)['Y']),ref if std=='selfid' else None)
save('H-QD.Y.full',logratio(network('H','spec')['Y'],network('QD','spec')['Y']))
save('H-QD.Y.electron',logratio(network('H','electron')['Y'],network('QD','electron')['Y']))
where='Nu_906/rates/ref/echo/base/data/markers + results/abundances'
registered=[float(r['first_W_P']) for r in read('Nu_906/rates/ref/echo/base/data/markers') if int(r['loss'])]
assert len(registered)==82
stamp=math.fsum(registered)/len(registered)
save('H.t_ref.period_1s',stamp,None,'s','coupling.series uses mean first_W_P when M is disabled')
for name in ('zero','QD','H','H_equal'):
    r=abundance(name,'first')
    assert abs(float(r['seconds'])-stamp)<1e-7
    save(name+'.first.D/H',observ(r)['D'],None,'number ratio')
    save(name+'.first.Y_fraction_of_final',100*observ(r)['Y']/observ(abundance(name))['Y'],None,'%')
save('H.first.Xn_free',float(abundance('H','first')['neutron']),'0.12','fraction')
save('H.800.Xn_free',float(abundance('H','800')['neutron']),None,'fraction')
save('ideal.800.Xn_equilibrium',1/(1+math.exp(1.293/0.8)),None,'fraction')
where='Nu_906/rates/results/clock_stocks'
def mark(p):
    return get(where,q='3200',table='L',case='1',point=p)
def stock(p):
    return logratio(mark(p)['dst_N'],mark(p)['src_N'])
def delay(p):
    return float(mark(p)['dst_t'])-float(mark(p)['src_t'])
k=float(read('Nu_906/rates/ref/echo/base/data/control_control_weak')[0]['n_to_p_s_inv'])
save('Rates.H.D6',float(mark('D6')['dst_keV']),None,'keV')
save('Rates.H.He10',float(mark('He10')['dst_keV']),None,'keV')
save('Rates.H-QD.N.200-He10',stock('He10')-stock('T200'),'6819')
save('Rates.H-QD.vacuum.200-He10',-1e6*k*(delay('He10')-delay('T200')),'6294',comment='from durations, not stage quadrature')
save('Rates.H-QD.N.200-end',stock('end')-stock('T200'))
save('Rates.H-QD.N.He10-end',stock('end')-stock('He10'))
save('Rates.H-QD.Y-N.end',float(mark('end')['delta_YminusN']))
save('Rates.H-QD.Y-N.He10',float(mark('He10')['delta_YminusN']))
where='results/he3_states'
for left,right in [('MH','VQMH_neff'),('M','VQM_neff')]:
    norms={}
    for mode in ['full','common','reduced','other_fit']:
        a,b=[observ(get(where,name=n,mode=mode,**primary)) for n in (left,right)]
        vals=[logratio(b[k],a[k]) for k in ('D','Y','Li','He3late')]
        refs={'full':[None,None,None,'7.248'],'common':['20.074','35.607','21.960',None],'reduced':['0.176','0.040','-0.221','0.095']}.get(mode,[None]*4) if left=='MH' else [None]*4
        for k,x,c in zip(('D','Y','Li','He3late'),vals,refs):
            save(left+'.'+mode+'.'+k,x,c)
        norms[mode]=math.hypot(*vals[:3])
        save(left+'.'+mode+'.norm',norms[mode],{'full':'46.40','reduced':'0.285'}.get(mode) if left=='MH' else None)
    save(left+'.suppression',norms['full']/norms['reduced'],'162.5' if left=='MH' else '7.86','factor')
where='rv_sense/alpha_scan'
# Interpolation check, deliberately independent of the network root search.
def curves(name):
    r=sorted(filt(where,name=name),key=lambda v:float(v['alpha']))
    grid=np.array([float(v['alpha']) for v in r])
    data=np.array([[float(v[k]) for k in ('D','Y','Li')] for v in r])
    assert len(grid)==65 and np.all(np.diff(data,axis=0)>0)
    return CubicSpline(grid,np.log(data)*1e6)
for left,right in [('MH','VQMH_neff'),('M','VQM_neff')]:
    L,R=curves(left),curves(right)
    def contrast(b,a=1.):
        return R(b)-L(a)
    optimum=minimize_scalar(lambda b:np.linalg.norm(contrast(b)),bounds=(0.,1.),method='bounded',options={'xatol':1.e-11})
    ref=float(get('rv_sense/joint',src=left,dst=right,q='3200',scheme='A')['alpha'])
    assert optimum.success and abs(optimum.x-ref)<5.e-7
    save(left+'.argmin_C(1,b)',optimum.x,'0.897006' if left=='MH' else None,'coefficient')
    if left=='MH':
        for k,channel in enumerate(('D','Y','Li')):
            root=brentq(lambda x:contrast(x)[k],0.,1.)
            ref=float(get('rv_sense/paired_roots',src=left,dst=right,channel=channel,quantity='full',reduce='right')['alpha'])
            assert abs(root-ref)<5.e-7
            save('MH.zero_C(1,b).'+channel,root,None,'coefficient')
        for std in ('id','selfid'):
            r=get('rv_pairs/roots',instant=std,**primary)
            root=brentq(lambda x:contrast(x,x)[2]-float(r['id_contrast']),0.,1.)
            assert abs(root-float(r['root']))<2.e-5
            save('MH.zero_C(a,a)_minus_'+std+'.Li',root,None,'coefficient','same amplitude on both histories, subtract instantaneous contrast')
for std in ('id','selfid'):
    arr=filt(where,name='H')
    spline=CubicSpline([float(r['alpha']) for r in arr],[float(r['Y_'+std]) for r in arr])
    root=brentq(spline,0.,1.)
    save('H.Y.alpha_star.'+std,root,'0.107' if std=='selfid' else None,'coefficient')
    save('H.Y.loss_to_zero.'+std,100*(1-root),None,'%')
    save('H.Y.alpha=0.9.'+std,float(spline(.9)))
    save('H.Y.alpha=0.1.'+std,float(spline(.1)))
with (out/'checks.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['source','quantity','unit','computed','opinion','abs_error','relative_error','rounding_tolerance','status','note'])
    w.writerows(rows)
print('Reduced',len(rows),'quantities from archived runs.')
for r in rows:
    if r[-2]=='discrepancy':
        print('Rounding mismatch:',r[1],r[3],r[4])
