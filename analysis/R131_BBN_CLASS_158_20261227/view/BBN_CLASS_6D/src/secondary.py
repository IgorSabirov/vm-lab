"""Separate continuation from last fit; archive-grid derivatives only propose steps.
The center vectors are from the 12-point CLASS replay in BBN_CLASS_158.
Trial acceptance always uses a fresh fine-grid CLASS spectrum.
"""
from search import *
def warm(c,m):
    pick=[p for p in csv.DictReader((base/'data/profile_minima.csv').open()) if p['case']==c and p['CLASS_grid']=='fine' and ('SimAll' in p['data'])==(m=='lowee')]
    assert len(pick)==1
    p=pick[0];tag=c+'_'+m
    x=(np.array([float(p[k]) for k in ('omega_b','omega_c','H0','n_s','ln_1e10_As','tau')])-CENTER)/SCALE
    x[4]-=2*float(p['tau'])/SCALE[4]
    vs=np.load(base/'data/replayed.npz')
    v=vs[tag+'_fine']
    assert abs(chi(v,m)-float(p['sum']))<1e-4
    J=np.load(base/'data'/(tag+'.jac.npz'))['J']
    return x,v,J
def test(t):
    c,m=t
    x,v,J=warm(c,m)
    u,stats=modelstep(x,v,J,m,1.0)
    log(c,m,'predicted',round(stats['predicted_gain'],7),'step',np.round(u,4))
    if len(sys.argv)>1:
        return search(c,m,x,v,J,'secondary',int(sys.argv[2]))
if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=int(sys.argv[1]) if len(sys.argv)>1 else 1) as pool:
        list(pool.map(test,[(c,m) for m in modes for c in CASES]))
