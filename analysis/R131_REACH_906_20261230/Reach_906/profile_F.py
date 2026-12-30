"""Secondary diagnostics, separate from the grid. Fixed omega. No fitted sources in the grid."""
from analysis import *
from scipy.optimize import brentq
def metrics():
    v=json.loads((SRC/'rates/ref/echo/results/fit_covariance.json').read_text())['L']
    obs=np.array(v['data']);V=np.array(v['total'])
    ix=[0,1,3,4,5]
    W=np.linalg.inv(V[np.ix_(ix,ix)])
    beta=W@V[ix,2]
    var=V[2,2]-beta@V[ix,2]
    def score(a):
        D,nD,nH,Y,N,Li=a
        r=np.array([D,Y,Li,.0223,N,Y])-obs
        b=r[ix];h=r[2]-beta@b
        return b@W@b+min(h,0.)**2/var
    return score
def profile():
    db=database()
    new=[]
    gref=[0]*24
    G=list(vectors(-1))
    names=['M%02d'%(j+1)for j in range(len(G))]
    f0=db[0][0,0]
    jobs=ProcessPoolExecutor(max_workers=7)
    @lru_cache(None)
    def more(f):
        if f not in db:
            runs=list(jobs.map(solve_one,[(f,t,d,800,801,'A')for t,d in EVENTS],chunksize=3))
            new.extend(runs)
            db[f]={ (r['t'],r['E']): [r[k] for k in ('D5','nD','nH','Y','Neff','Li10')]for r in runs}
            db[f][0,0]=f0
            save('additional.csv',new)
        a=tensor(-1,db[f])
        res=[contrast(a,g)for g in G]
        j=max(range(len(G)),key=lambda j:abs(res[j]['rel']))
        print('F',f,names[j],res[j]['rel'],res[22]['D'],flush=True)
        return a,res,j
    def env(f):
        _,r,j=more(f)
        return abs(r[j]['rel'])-.012
    th=brentq(env,16.,32.,xtol=2.e-5)
    def match(f):return more(f)[1][22]['D']-more(32.)[1][22]['D0']
    matched=brentq(match,16.,32.,xtol=2.e-6)
    small=[.001,.01,.025,.05,.1]
    scores=[];cal=metrics()
    for f in [0.]+small+SCALES:
        if f:a=more(f)[0]
        for name,g in zip(['MH']+names,[gref]+G):
            y=a[np.array(g),np.arange(24)].mean(axis=(0,1)) if f else f0
            scores.append(dict(ID=name,F=f,chi2=cal(y)))
    save('fit_grid.csv',scores)
    sel=[]
    for tag,x in [('threshold',th),('below',math.floor(100*th)/100),('above',math.ceil(100*th)/100),('match',matched)]:
        a,r,j=more(x)
        if tag=='match':j=22
        sel.append(dict(case=tag,F=x,ID=names[j],**r[j],vs_MH32=r[j]['D']/more(32.)[1][22]['D0']-1))
    save('refined_F.csv',sel)
    for n in ['MH']+names:
        opt=min([r for r in scores if r['ID']==n],key=lambda r:r['chi2'])
        if n=='MH'or opt['F']!=0:print(opt)
    jobs.shutdown()
if __name__=='__main__':profile()
