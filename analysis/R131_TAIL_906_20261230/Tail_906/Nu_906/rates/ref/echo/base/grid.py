from coupling import *
from itertools import product,permutations
from concurrent.futures import ProcessPoolExecutor
import os,json,sys
channels='D5 Yp Li10 Neff mass_error Tmax_keV Tmin_keV directLi10 Be10 energy_jump shooting_error Tstart_keV final_store_plus_cold'
workers=int(os.getenv('JOBS','5'))
om=.0223
def getjob(tup):
    case,dim,mode,q,tab,f,l,w,s=tup
    runs=[];times=[];v=[]
    for m in range(16):
        y,k,t,b,units=compute(w,s,m,mode,dim,w=om,F=f,lam=l,q=q,table=tab)
        v.append(y[:3])
        if m&8 and f>0:
            assert y[9]<1e-11 and y[10]<2.1e-13
            assert y[11]>=y[5]-1e-9
            assert y[12]>=float(b.sum())*f*(1+.75*.2928/1.175)-1e-12
        runs.append([*tup,m,name(m),str(units),b.sum()*f,l*t@b/b.sum(),*y])
        if case in ['main','short'] and q==3200 and tab=='L':
            times.extend([[case,w,s,m,name(m),a*l,r*f,u] for a,r,u in zip(t,b,k)])
    a=np.stack(v)
    log=np.log(a/a[0])*1e6
    mob=log.copy()
    for bit in [1,2,4,8]:
        for m in range(16):
            if m&bit:mob[m]-=mob[m^bit]
    sh=np.zeros((4,3))
    for seq in permutations(range(4)):
        b=0
        for i in seq:
            n=b|(1<<i);sh[i]+=(log[n]-log[b])/24;b=n
    alt=np.stack([sum(mob[m]/m.bit_count()for m in range(1,16) if m>>i&1) for i in range(4)])
    err=float(max(np.max(abs(sh-alt)),np.max(abs(log[-1]-sh.sum(0))),np.max(abs(log[-1]-mob.sum(0)))))
    assert err<1e-7
    if mode=='passive':
        assert all((mob[m]==0).all()for m in range(16)if m&3)
    terms=[[*tup,'interaction',m,name(m),*mob[m]] for m in range(1,16)]
    terms.extend([*tup,'Shapley',1<<i,c,*sh[i]]for i,c in enumerate(bits))
    for label,d in [('total',log[15]),('sum_single',sum(mob[i]for i in [1,2,4,8])),('sum_mixed',sum(mob[i]for i in range(16)if i.bit_count()>1)),('VQ_given_MH',log[15]-log[12]),('H_given_VQM',log[15]-log[7]),('M_given_VQH',log[15]-log[11]),('Q_given_VMH',log[15]-log[13]),('V_given_QMH',log[15]-log[14])]:
        terms.append([*tup,'contrast',-1,label,*d])
    return runs,terms,times,err
def cases():
    for dim,case in [(24,'main'),(4,'short')]:
        for tab,q in product('LR',[800,1600,3200]):
            yield case,dim,'main',q,tab,1.,1.
    for mode in ['passive','other','support','revdrive','dephase','early','plus','first','equal','common']:
        yield mode,24,mode,1600,'L',1.,1.
    for mode in ['plus','dephase']:
        yield 'short_'+mode,4,mode,1600,'L',1.,1.
    for f,l,n in [(1.,.5,'fast'),(1.,2.,'slow'),(.5,1.,'half'),(0.,1.,'empty')]:yield n,24,'main',1600,'L',f,l
def check():
    rows=[]
    for r in e.read('data/standard.csv'):
        t,b,_=series(r['word'],1,4 if int(r['mask']) else 0,dim=4)
        if not int(r['mask']):t=np.array([float(r['ref'])])
        a=e.solve(r['word'],law=(t,b),q=int(r['q']),table=r['table'],w=float(r['omega']),lam=float(r['lambda']))
        v=[float(r[k]) for k in ['D5','Yp','Li10','Neff']]
        rows.append([r['word'],r['mask'],r['q'],r['table'],r['omega'],r['lambda'],r['ref'],*list((a[:4]/v-1)*1e6)])
    e.write('standard_check','word mask q table omega lam ref D_ppm Y_ppm Li_ppm Neff_ppm',rows)
    return np.max(np.abs([r[7:]for r in rows]))
def main():
    jobs=[(*c,w,s)for c in cases() for w,s in product('AB',signs)]
    if '--short' in sys.argv:jobs=[t for t in jobs if t[1]==4]
    else:full()
    diff=check()
    print('Standard baseline maximum numerical differences (ppm)',diff,flush=True)
    assert diff<1.e-5
    runs=[];terms=[];times=[];err=0.
    with ProcessPoolExecutor(workers)as pool:
        for a,b,c,d in pool.map(getjob,jobs):
            runs.extend(a);terms.extend(b);times.extend(c);err=max(err,d)
    h='case dim mode q table F lambda word sign '
    e.write('runs',h+'mask label units dose mean_s '+channels,runs)
    e.write('terms',h+'type mask label D Y Li',terms)
    e.write('events','case word sign mask label age_s fraction T_keV',times)
    print('N',len(runs),'max closure ppm',err,'events',len(times))
    Path('out/grid.json').write_text(json.dumps(dict(runs=len(runs),terms=len(terms),events=len(times),closure_ppm=err,max_standard_ppm=float(diff)),indent=1))
if __name__=='__main__':main()
