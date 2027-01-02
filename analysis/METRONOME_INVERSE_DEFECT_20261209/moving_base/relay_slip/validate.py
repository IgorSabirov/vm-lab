from threshold import *
from full import run as full_run
def independent(job):
    ph,d,h=job
    base=.025
    y,s=state(ph,d,base)
    ids=np.r_[np.ones(300,dtype=int),0,np.full(699,2,dtype=int)]
    initial=np.r_[y[0],y[2+ids],y[5+ids],s[ids]]
    P=orbit(base)[2]
    _,ev=full_run(initial,420*P,h)
    label,err=verdict([ev[300],ev[0],ev[301]],P,420)
    exact=outcome(ph,d,base)[0]
    return [ph,d,h,label,err,exact]
def sweep(job):
    ph,d=job
    return [ph,d,*outcome(ph,d,.05,False,260)]
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('which',choices=['full','scan']);a=ap.parse_args()
    xs=pd.read_csv(D/'extrema.csv').iloc[0]
    if a.which=='full':
        jobs=[(ph,d,h) for ph,crit in [(xs.cusp_phase,.0171474),(xs.peak_phase,.0196316)] for d in [.018,crit-.00018,crit+.00018] for h in [.003125,.0015625]]
        with ThreadPoolExecutor(6) as ex:p=pd.DataFrame(ex.map(independent,jobs),columns='phase delay h label err reference'.split())
        p.to_csv(D/'full_checks.csv',index=False);print(p.to_string(index=False))
    else:
        phases=np.r_[np.arange(48)/48,xs.cusp_phase,xs.peak_phase]
        ds=np.unique(np.round(np.r_[np.arange(.01,.051,.001),np.arange(.0165,.0201,.0002)],8))
        jobs=[(p,d) for p in phases for d in ds]
        with ThreadPoolExecutor(6) as ex:p=pd.DataFrame(ex.map(sweep,jobs),columns='phase delay label err horizon'.split())
        p.to_csv(D/'monotonicity.csv',index=False)
        print('tested',len(p),'reversals',sum((g.label.diff()>0).sum() for _,g in p.groupby('phase')))
