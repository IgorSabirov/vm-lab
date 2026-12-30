"""Small-kick check from the one-pulse derivatives. Run after kick.py."""
from kick import *
from functools import lru_cache
@lru_cache(None)
def pulse(dose,q,age,birth):
    return e.solve('A',w=.02230,q=q,table='L',law=(np.array([age]),np.array([dose])),birth=birth)[:3]
def partial(dose,q,t,b,h):
    y=pulse(dose,q,t,b)
    def g(v,w):
        return 1.e6*np.log(pulse(dose,q,t+v,b+w)/y)
    pt=(4*g(h,0.)-g(h*2,0.))/(2*h)
    pb=-(4*g(0.,-h)-g(0.,-2*h))/(2*h) if b else np.zeros(3)
    return pt,pb
if __name__=='__main__':
    rows=read('kick_bbn',OUT)
    arr=[]
    for s,m,q,h in product([1,-1],['M','MH','VQMH'],[1600,3200],[.05,.01]):
        a={float(r['Fkick']):r for r in rows if int(r['sign'])==s and r['mask']==m and r['mode']=='full' and int(r['q'])==q and float(r['h'])==HH[0]}
        z=a[0.]
        t0=float(z['age_mean_s'])
        b0=t0 if m!='M' else 0.
        dose=float(Fr(z['dose_units'])/4608)
        pt,pb=partial(dose,q,t0,b0,h)
        for f,r in a.items():
            if f==0. or r['dose_units']!=z['dose_units']:continue
            dt=(float(r['age_mean_s'])-t0)/f
            db=(float(r['birth_s'])-float(z['birth_s']))/f if b0 else 0.
            actual=np.array([float(r['slope_'+k])for k in ('D','Y','Li')])
            pred=pt*dt+pb*db
            rec=dict(sign=s,mask=m,q=q,step_s=h,Fkick=f,dt_df=dt,db_df=db)
            for name,zeta in [('sens_time',pt),('sens_birth',pb),('time',pt*dt),('birth',pb*db),('pred',pred),('actual',actual),('delta_ppm',(actual-pred)*f)]:
                rec.update({name+'_'+k:v for k,v in zip(('D','Y','Li'),zeta)})
            arr.append(rec)
    save('scale',arr)
    print('one-pulse reference solves',pulse.cache_info().misses)
