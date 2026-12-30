"""Compute errors for each contrast on the same key, without varying cosmology."""
from base import *
def v(row,p=''):return np.array([float(row[p+j])for j in CH])
def run():
    cov=read('bridge')
    bd={(r['table'],r['name'],float(r['rtol']),r['key'],float(r['shift'])):r for r in cov}
    d=[];fine=3e-11
    for r in read('solver_deriv'):
        if r['table']!='L':continue
        k=r['key'];h=float(r['h']);x=v(r,'A_');y=v(r,'R5_')
        z=np.log(v(bd['L','QD',fine,k,h],'PR_')/v(bd['L','QD',fine,k,-h],'PR_'))/(2*h)
        d.append(dict(key=k,h=h,**vec(x,pre='A_'),**vec(y,pre='R5_'),**vec(z,pre='P_'),**vec((z-x)/x*100,pre='P_A_pct_'),**vec((y-x)/x*100,pre='R5_A_pct_'),**vec((z-x)*1e6,pre='P_A_ppm_per_unit_')))
    write('derivatives',d)
    idx={(r['table'],r['dst'],int(r['q'])):r for r in read('solver_contrast')}
    ctr=[];budget=[]
    for t,n,q in idx:
        if q!=3200:continue
        ref=idx[t,n,q];b=ref['src']
        for tol in [1e-9,fine]:
            def term(n):return v(bd[t,n,tol,'base',0.])
            try:err=term('MH')-term('H')-term('M')+term('QD') if n=='MH_cross' else term(n)-term(b)
            except KeyError:continue
            a=v(ref,'A_')
            ctr.append(dict(table=t,src=b,dst=n,rtol=tol,**vec(a,pre='A_'),**vec(a+err,pre='P_'),**vec(err,pre='diff_')))
        if t!='L':continue
        for j,k in enumerate(CH):
            a=v(ref,'A_')[j];rad=v(ref,'diff_')[j];lib=v(idx['R',n,q],'A_')[j]-a
            grid=a-v(idx[t,n,1600],'A_')[j]
            pp=[x['diff_'+k] for x in ctr if x['table']=='L' and x['dst']==n and x['rtol']==fine]
            budget.append(dict(src=b,dst=n,channel=k,L=a,R_minus_L=lib,grid_3200_minus_1600=grid,Radau_minus_A=rad,PRkernel_minus_A=pp[0]if pp else '',grid_below_Radau=int(abs(grid)<abs(rad)),grid_below_PR=int(abs(grid)<abs(pp[0]))if pp else ''))
    write('bridge_contrast',ctr);write('budget',budget)
    cuts=[]
    u=read('window_norm',True)
    for w,n,m in [('A','9','deph'),('B','10','conj')]:
        z=next(r for r in read('extend_summary',True) if (r['word'],r['sign'],r['n'],r['case'])==(w,'-1',n,m))
        for mode in ['raw','dose','neff']:
            def lookup(t,q):return next(r for r in u if (r['word'],r['sign'],r['n'],r['case'],r['mode'],r['table'],r['q'])==(w,'-1',n,m,mode,t,str(q)))
            x=lookup('L',3200)
            cuts.append(dict(word=w,sign=-1,n=n,case=m,mode=mode,raw_units=z['delta_units_exact'],F=x['F'],**vec(v(x)),**vec(v(lookup('R',3200))-v(x),pre='R_minus_L_'),**vec(v(x)-v(lookup('L',1600)),pre='grid_')))
    write('cuts',cuts)
    close=[]
    for m,t,h in product(['QD','M'],'LR',[.001,.0005]):
        a=[u for u in read('bands')if u['mask']==m and u['table']==t and float(u['h'])==h and u['q']=='3200']
        assert len(a)==22
        for b,x in zip(a[:16],a[1:17]):assert b['hi']==x['lo']
        sums=sum(v(x,'slope_')for x in a[:17]);tot=v(a[17],'slope_')
        close.append(dict(table=t,mask=m,h=h,**vec(sums,pre='sum_'),**vec(tot,pre='all_'),**vec(sums-tot,pre='residual_')))
    write('band_closure',close)
    summary=[]
    for dst in ['M','H','H_equal','VQMH','VQMH_dose','VQMH_neff','VQM_neff']:
        for q in [1600,3200]:
            a=[r for r in read('splice')if r['dst']==dst and r['q']==str(q)]
            assert len(a)==13
            for lo,hi in [(200,10000),(122,10000),(100,122),(80,100),(64,80),(0,64),(0,10000)]:
                data=[r for r in a if float(r['hi'])<=hi and float(r['lo'])>=lo]
                avg=sum(v(r)for r in data);gap=sum(v(r,'half_difference_')for r in data)
                if lo==0 and hi==10000:
                    if dst=='VQM_neff':base=v(next(r for r in read('donor') if r['word']=='A' and r['sign']=='1' and r['sector']=='off' and r['mode']=='neff' and r['q']==str(q)))
                    else:base=v(idx['L',dst,q],'A_')
                    assert max(abs(avg-base))<.001
                summary.append(dict(src=a[0]['src'],dst=dst,q=q,lo=lo,hi=hi,**vec(avg),**vec(gap,pre='half_gap_')))
    write('windows',summary)
if __name__=='__main__':run()
