"""Follow-up after detecting the first resolved pairs. Left history rescaled to the right."""
from audit import *
from scipy.optimize import brentq
ev=defaultdict(list)
for r in read('extend_events'):ev[r['run']].append((float(r['age_s']),float(Fraction(r['fraction']))))
src=read('extend_runs')
def pair(job):
    q,r=job
    k={u:r[u]for u in ('word','sign','n','case')};names=dict(color=('real_minus','MH'),deph=('real_minus','real_deph'),conj=('i_minus','i_conj'))
    a,b=[one(src,q=q,name=name,**{u:k[u]for u in ('word','sign','n')}) for name in names[k['case']]]
    target=float(b['Neff'])
    x=float(Fraction(b['units'])/Fraction(a['units']))
    def law(z):return tuple(np.ascontiguousarray(i)for i in np.array(ev[z['run']]).T)
    @lru_cache(None)
    def get(F):return e.solve(k['word'],w=.02230,q=q,F=F,table='L',law=law(a),birth=c.begin,details=True)
    ref=vec(b,default)
    assert max(abs(1e6*np.log(get(1.)[0][:3]/vec(a,default))))<1e-6
    y=1.0 if ev[a['run']]==ev[b['run']] else brentq(lambda f:get(f)[0][3]-target,.8,1.2,xtol=4e-14)
    assert abs(get(y)[0][3]-target)<1e-11
    design=[];events=[]
    for tab in ('L','R'):
        if tab=='R' and q<3200:continue
        control=ref if tab=='L' else e.solve(k['word'],w=.02230,q=q,F=1.,table='R',law=law(b),birth=c.begin)[:3]
        for mode,F in [('raw',1.),('dose',x),('neff',y)]:
            z,t=get(F) if tab=='L' else e.solve(k['word'],w=.02230,q=q,F=F,table=tab,law=law(a),birth=c.begin,details=True)
            assert z[4]<1.e-8
            if tab=='L':
                for (age,h),T in zip(ev[a['run']],t):
                    events.append(dict(**k,q=q,mode=mode,left=a['run'],age_s=age,weight=h*F,T_keV=T))
            if mode=='neff':assert abs(z[3]-target)<1.e-11
            design.append(dict(**k,q=q,table=tab,mode=mode,left=a['run'],right=b['run'],F=F,units=F*float(Fraction(a['units'])),target_units=float(Fraction(b['units'])),Neff=z[3],target=target,**dct(1.e6*np.log(z[:3]/control)),**dct(z[:3],'left_'),**dct(control,'right_')))
    return design,events
if __name__=='__main__':
    with ProcessPoolExecutor(int(os.getenv('WINDOW_JOBS','3')))as pool:
        x=list(pool.map(pair,product([1600,3200],read('extend_summary'))))
        for i,file in enumerate(['window_norm','window_events']):write(file,[r for y in x for r in y[i]])
