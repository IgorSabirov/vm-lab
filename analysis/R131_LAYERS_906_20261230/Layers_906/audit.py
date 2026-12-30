"""Reconstruct mechanisms and contrasts using full-precision file outputs."""
from probe import *
from fractions import Fraction
from collections import defaultdict
C=['D','Y','Li']; default=['D5','Yp','Li10']
def read(name,**kw):
    data=e.read(name+'.csv' if '/' in name else str(OUT/(name+'.csv')))
    return [r for r in data if all(str(r[k])==str(v) for k,v in kw.items())]
def vec(r,keys=C,prefix=''):return np.array([float(r[prefix+k]) for k in keys])
def log(a,b):return 1.e6*np.log(vec(a,default)/vec(b,default))
def dct(a,pre=''):return {pre+k:v for k,v in zip(C,a)}
def one(rows,**kw):
    data=[r for r in rows if all(str(r[k])==str(v)for k,v in kw.items())]
    assert len(data)==1,(len(data),kw)
    return data[0]
def doses():
    rows=[];checks=[]
    old=read('../results/fscan_runs',F=1.0)
    prev=read('out/terms',case='main')
    for s,tab,q in product((1,-1),'LR',[800,1600,3200]):
        k=dict(sign=s,table=tab,q=q)
        x={int(r['mask']):r for r in old if all(r[f]==str(v)for f,v in k.items())}
        if not x:continue
        def add(name,v):rows.append(dict(**k,contrast=name,**dct(v)))
        parts={}
        for lab,m in [('external',0),('BH1',8)]:
            parts[lab]=[log(x[16+m],x[m]),log(x[m+4],x[16+m]),log(x[m+4],x[m])]
            for name,delta in zip(['dose','shape','M'],parts[lab]):add(lab+'_'+name,delta)
        for name,v in zip(['dose','shape','MH'],np.array(parts['BH1'])-parts['external']):add('interaction_'+name,v)
        add('full_minus_QD',log(x[15],x[0]))
        add('full_minus_MH',log(x[15],x[12]))
        add('VQ_minus_QD',log(x[3],x[0]))
        vals=[r for r in prev if r['word']=='A' and all(r[f]==str(v)for f,v in k.items())]
        if not vals:continue
        z={int(r['mask']):vec(r) for r in vals if r['type']=='interaction'}
        for m in (1,2,4,8):
            res=sum(v/i.bit_count() for i,v in z.items()if i&m)
            direct=vec(one(vals,type='Shapley',mask=m))
            checks.append(dict(**k,mask=m,**dct(res),err_ppm=max(abs(res-direct))))
            assert max(abs(res-direct))<1e-6
    write('doses',rows);write('shapley',checks)
def slopes():
    data=[];table=[];errors=[];ts=read('markers',q=3200,period=1.,mask=0)
    for tab in 'LR':
        f,abc=e.variants[tab]
        def evaluate(T):
            t=T/(T0*10)
            y=np.array([np.interp(t,e.grid,ff) for ff in f])
            return y,y*abc[0]*t**abc[1]*np.exp(abc[2]/t)
        for row in read('rates',table=tab):
            a,b=evaluate(float(row['T_keV']))
            for z,key in [(a,'f_'),(b,'r_')]:
                x=vec(row,e.ids,key);errors.append(max(abs((x-z)/np.maximum(abs(z),1.e-250))))
        for T in (162,122,113,84,64,61,60,55,50,46):
            row=one(ts,table=tab,point='T'+str(T))
            y,r=evaluate(T);u,s=evaluate(T+1);h=1.e-5
            slope=np.log(evaluate(T+h)[0]/evaluate(T-h)[0])/(2*h)
            der=-abc[2]*T0*10/T**2
            data.append(dict(table=tab,T_keV=T,B_keV=-abc[2][0]*T0*10,exp_per_keV_pct=100*der[0],dlog_pct=100*(der[0]+abc[1,0]/T+slope[0]),step_pct=100*(s[0]/r[0]-1),photo_rate=r[0],**{k:row[k] for k in ('photo_H','photo_capture_flux','frac_He4','frac_Be7','weak_np','weak_pn','t_s','dt_dx','H_s')}))
            for j,name in enumerate(e.ids):
                table.append(dict(table=tab,T_keV=T,reaction=name,forward=y[j],reverse=r[j],forward_power=T*slope[j],reverse_power=T*(slope[j]+der[j])+abc[1,j],ratio_120_60=evaluate(120)[0][j]/evaluate(60)[0][j]))
    assert max(errors)<1e-10,max(errors)
    write('photo',data);write('rate_slopes',table)
    return float(max(errors))
def budgets():
    arr=[];base=read('match_color',word='A',sign=1)
    main=vec(one(base,table='L',q=3200,mode='raw'))
    def add(test,origin,delta,F=1):
        arr.append(dict(test=test,source=origin,F=F,**dct(delta),abs_D=abs(delta[0])))
    alt=read('out/alt',word='A',sign=1)
    for r in alt:
        add(r['case'],'Four q1600',vec(r,C,'color_')-vec(one(alt,case='main'),C,'color_'))
    for mode in ['dose','neff']:add(mode,'match_color',vec(one(base,q=3200,table='L',mode=mode))-main)
    add('R-L','match_color',vec(one(base,q=3200,table='R',mode='raw'))-main)
    add('3200-1600','match_color',main-vec(one(base,q=1600,table='L',mode='raw')))
    for name in ['mix_summary','mix_window_summary']:
        for r in read(name,word='A',sign=1,table='L',q=3200,case='color'):
            add(r['method'],name,vec(r,C,'delta_'))
    for stress in [2,3]:
        z=read('weak',table='L',q=3200,stress=stress)
        add('weak_'+str(stress),'weak',vec(one(z,mask=15))-vec(one(z,mask=12)))
    a=read('gate_bbn',table='L',q=3200,sign=1,h=0.00625)
    for F in [0.,.25,.5,1.,2.]:
        def contrast(mode):
            return log(one(a,F=F,mode=mode,mask='VQMH'),one(a,F=F,mode=mode,mask='MH'))
        for mode in ['kick','both','kick_fix']:add(mode,'gate_bbn',contrast(mode)-contrast('after'),F)
    x=read('doses',sign=1,q=3200,table='L')
    add('without_H','fscan_runs',log(one(read('../results/fscan_runs',sign=1,q=3200,table='L',F=1.),mask=7),one(read('../results/fscan_runs',sign=1,q=3200,table='L',F=1.),mask=4))-main)
    write('budget',sorted(arr,key=lambda r:(r['F']!=1,-r['abs_D'])))
def timing():
    x=read('markers');out=[]
    idx={(r['table'],int(r['q']),float(r['period']),int(r['mask']),r['point']):r for r in x}
    for table,q,period in product('LR',[800,1600,3200],[.5,1.,2.]):
        def fetch(m,pt):return idx[table,q,period,m,pt]
        def dt(p):return float(fetch(8,p)['t_s'])-float(fetch(0,p)['t_s'])
        for point in ['D1e-6','D1e-5','D1e-4','D1e-3','He10','He50','He90','He99']:
            row=dict(table=table,q=q,period=period,point=point,delta_t=dt(point),from_weak=dt(point)-dt('weak_cross'),from_T800=dt(point)-dt('T800'))
            for m in [0,8]:
                row.update({c.name(m)+'_'+name:fetch(m,point)[name]for name in ('T_keV','t_s','free_n','N','frac_He4')})
            out.append(row)
    write('clock_threshold',out)
    return max(abs(r['from_weak']-one(out,q=1600,period=r['period'],table=r['table'],point=r['point'])['from_weak'])for r in out if r['q']==3200)
if __name__=='__main__':
    doses();budgets()
    z=dict(max_relative_error_12_rates=slopes(),max_dt_change_s=timing())
    for key in ('density','mixed','total'):
        z[key+'_max']=np.max(abs(np.array([vec(x,C,key+'_') for x in read('crossed',q=3200)])),axis=0).tolist()
    z['max_control_ppm']=max(float(r['control_ppm'])for r in read('crossed'))
    z['shapley_error']=max(float(r['err_ppm']) for r in read('shapley'))
    z['max_release_temp_error_keV']=max(abs(float(r['stored_keV'])-float(r['T_keV']))for r in read('events'))
    z['max_release_age_error_s']=max(abs(float(r['t_input'])-float(r['t_s']))for r in read('events'))
    print(z)
    (OUT/'diagnostics.json').write_text(json.dumps(z,indent=2)+'\n')
