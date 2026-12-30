"""Check the numeric R131 statements of the supplied note against archived rows.
Use Python standard library only. Run thermal.py first to regenerate the background.
"""
from pathlib import Path
import argparse,csv,math,json,decimal
HERE=Path(__file__).resolve().parent
CH=['D','Y','Li']
NAMES=['dst_max_dlog']+CH
STATED={
    ('QD','H'):'5.04e-5 23.41 41.49 25.40',
    ('QD','H_equal'):'3.86e-5 17.89 31.87 19.73',
    ('MH','VQMH'):'3.17e-5 -0.219 -0.386 -0.232',
    ('MH','VQMH_neff'):'3.23e-5 0.047 0.084 0.052',
    ('MH','VQMH_dose'):'3.22e-5 2e-5 3e-5 0.001',
    ('M','VQM_neff'):'2e-8 4e-6 7e-6 5e-6'}
MAPPING={'M':0,'H':1,'H_equal':19,'VQMH':4,'VQMH_dose':24,'VQMH_neff':25}
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
def save(folder,name,rows):
    with (folder/(name+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
def main(base,folder):
    folder.mkdir(exist_ok=True,parents=True)
    results=base/'results'
    def load(n):return read(results/(n+'.csv'))
    ws={(r['src'],r['dst'],int(r['q']),int(r['mode'])):r for r in load('weak_stress')}
    bd={(r['src'],r['dst'],r['channel']):r for r in load('budget')}
    clocks={(r['table'],int(r['q']),int(r['case'])):r for r in load('clock_pairs')}
    off=next(x for x in load('donor')if (x['word'],x['sign'],x['q'],x['sector'],x['mode'])==('A','1','3200','off','neff'))
    claims=[];detail=[];neutron=[];matching=[];density=[]
    def test(title,key,qty,units,target,measured,file,upper=False):
        expected=float(target)
        delta=measured-expected
        inc=.5*10**decimal.Decimal(target).as_tuple().exponent if not upper else 0.
        accept=abs(measured)<expected if upper else abs(delta)<=inc
        claims.append(dict(claim=title,comparison=key,observable=qty,units=units,reference=target,obtained=measured,signed_error=delta,abs_error=abs(delta),relative_error=delta/expected if expected else '',limit=inc,criterion='strict_abs_bound' if upper else 'printed_rounding',verdict='pass' if accept else 'mismatch',source=file))
    for (src,dst),st in STATED.items():
        z=ws[src,dst,3200,2]
        for k,v in zip(NAMES,st.split()):
            test('table',src+'->'+dst,k,'ln' if k=='dst_max_dlog' else 'log-ppm',v,float(z[k]),'weak_stress.csv')
    for k,r in ws.items():
        for j in CH:assert abs((float(r['dst_'+j])-float(r['src_'+j]))-float(r[j]))<5.e-13
    for src,dst in sorted({(s,d)for s,d,q,m in ws}):
        for ch in CH:
            p,n,p0,n0=[ws[src,dst,q,m]for q,m in [(3200,2),(3200,3),(1600,2),(1600,3)]]
            a,b,ap,bp=[float(z[ch]) for z in (p,n,p0,n0)]
            assert a*b<0
            if dst=='VQM_neff':baseval=float(off[ch]);lib=None;clock=''
            else:
                v=bd[src,dst,ch]
                baseval=float(v['L']);lib=float(v['R_minus_L']);clock=float(clocks['L',3200,MAPPING[dst]]['clock_'+ch])
            detail.append(dict(src=src,dst=dst,channel=ch,src_plus=float(p['src_'+ch]),dst_plus=float(p['dst_'+ch]),plus=a,minus=b,odd=(a-b)/2,even=(a+b)/2,magnitude_gap=abs(a)-abs(b),
                               plus_grid=a-ap,minus_grid=b-bp,sign_stable=int(a*ap>0 and b*bp>0),L=baseval,L_plus=a+baseval,L_minus=b+baseval,clock=clock,stress_percent_L=100*a/baseval,stress_percent_clock=100*a/clock if clock else '',
                               R_minus_L=lib if lib is not None else '',abs_stress_over_abs_library=abs(a/lib) if lib else '',larger_than_library=int(abs(a)>abs(lib)) if lib else ''))
    signed={(z['dst'],z['channel']):z for z in detail}
    test('QD_zero_control','QD to null','src_max_dlog','ln','1.2e-8',float(ws['QD','H',3200,2]['src_max_dlog']),'weak_stress.csv')
    for d,ch,ref in [('H','Y','0.2'),('H_equal','D','0.3')]:
        test('same_pair_stress','QD->'+d,ch,'% of clock',ref,signed[d,ch]['stress_percent_clock'],'weak_stress.csv + clock_pairs.csv')
    test('clock','QD->H','Y','log-ppm','19332',signed['H','Y']['clock'],'clock_pairs.csv')
    test('clock','QD->H_equal','D','log-ppm','7988',signed['H_equal','D']['clock'],'clock_pairs.csv')
    test('matched_color','MH->VQMH_neff','D','log-ppm','20',signed['VQMH_neff','D']['L'],'budget.csv')
    test('max_clock_46_122','QD->H_equal','dt_dx','%','3.2',100*float(clocks['L',3200,19]['dt_dx_max_window']),'clock_pairs.csv')
    for q in (1600,3200):
        for t in ('L','R'):
            for ch in CH:
                item=max((v for (ta,iq,c),v in clocks.items() if iq==q and ta==t),key=lambda r:abs(float(r['density_'+ch])))
                density.append(dict(table=t,q=q,channel=ch,case=item['case'],comparison=item['src']+'->'+item['dst'],period=item['src_period'],value=item['density_'+ch]))
    test('density_contrast','All 46 pairs at L,R and q=1600,3200','max_abs','log-ppm','0.001',max(abs(float(d['value']))for d in density),'clock_pairs.csv',True)
    test('dose_stress','MH->VQMH_dose','max_abs','log-ppm','0.001',max(abs(float(ws['MH','VQMH_dose',q,k][ch])) for q in [1600,3200]for k in (2,3)for ch in CH),'weak_stress.csv',True)
    weak=load('clock_weak')
    rate=float(read(base/'ref/echo/base/data/control_control_weak.csv')[0]['n_to_p_s_inv'])
    factor=(1/879.4)/rate
    for t in ('L','R'):
        for q in [1600,3200]:
            for case in ('1','19'):
                record=next(qr for qr in weak if qr['table']==t and int(qr['q'])==q and qr['case']==case and qr['start']=='T800'and qr['stop']=='T200')
                f=lambda k:float(record[k])
                arc=[x for x in load('clock_stocks') if x['table']==t and int(x['q'])==q and x['case']==case and x['point']in ['T800','T200']]
                arc.sort(key=lambda x:float(x['src_keV']),reverse=True)
                assert len(arc)==2
                dt=(float(arc[1]['dst_t'])-float(arc[1]['src_t']))-(float(arc[0]['dst_t'])-float(arc[0]['src_t']))
                Nshift=1e6*math.log((float(arc[1]['dst_N'])/float(arc[1]['src_N']))/(float(arc[0]['dst_N'])/float(arc[0]['src_N'])))
                assert abs(dt-f('delta_s'))<1e-9 and abs(Nshift-f('total_ppm'))<1e-6
                model=-dt*1e6/879.4
                vacuum=f('vacuum')*factor
                bound=f('bound_credit')*factor
                extra=f('np_extra')+(1-factor)*(f('vacuum')+f('bound_credit'))
                residual=Nshift-model
                assert abs(vacuum+bound+extra+f('pn')-Nshift)<1.e-5
                neutron.append(dict(table=t,q=q,case=case,F=f('dst_F'),delta_s=dt,dN=Nshift,model_879_4=model,vacuum=vacuum,bound=bound,extra_np=extra,pn=f('pn'),residual=residual,residual_table_low=f('residual')))
                if t=='L'and q==3200 and case=='1':
                    test('neutron_excess_800_200','QD->H','dlnN - vacuum','log-ppm','7185',residual,'clock_stocks.csv + clock_weak.csv')
    pr=json.loads((results/'pair_summary.json').read_text())['late_transfer']
    ratio=(1+pr['heating'])**(-.75)
    assert abs(ratio-pr['eta_CMB_over_eta_BBN'])<2.e-14
    test('compensated','extra->photons','eta_CMB/eta_BBN','ratio','0.971',ratio,'pair_summary.json')
    test('compensated','extra->photons','heating-0.04','fraction','-5.1e-8',pr['heating']-.04,'pair_summary.json')
    samples=read(folder/'thermal_points.csv')
    arc=load('clock_stocks')
    checkpoint={(int(a['case']),a['point']):a for a in arc if a['table']=='L'and a['q']=='3200'}
    for r in samples:
        if r['dst']not in MAPPING or r['src']=='null':continue
        c=MAPPING[r['dst']]
        kt=float(r['keV']);m='T'+format(kt,'g')
        if (c,m)not in checkpoint:continue
        orig=checkpoint[c,m]
        matching.append(dict(src=r['src'],dst=r['dst'],level=r['level'],keV=kt,dt_DOP853=r['dt'],dt_Rates=orig['dt'],err_dt=float(r['dt'])-float(orig['dt']),eta_shift=r['delta_eta_over_eta'],baryon_shift=orig['delta_rho_fraction'],err_eta=float(r['delta_eta_over_eta'])-float(orig['delta_rho_fraction'])))
    for key,rows in [('claims',claims),('stress_signed',detail),('neutron',neutron),('thermal_matching',matching),('density_max',density)]:save(folder,key,rows)
    print('Quote checks:',len(claims),'differences:',[(a['claim'],a['comparison'])for a in claims if a['verdict']=='mismatch'])
    print('archived anchors checked:',len(matching),'max errors at finest |dt|, |eta|',*[max(abs(r[k])for r in matching if r['level']=='2')for k in ['err_dt','err_eta']])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,default=HERE.parent/'rates');p.add_argument('--out',type=Path,default=HERE)
    args=p.parse_args();main(args.source,args.out)
