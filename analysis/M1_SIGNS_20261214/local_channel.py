"""Local test of the majority decision, computed in model7."""
from full import *
X={};rows=[]
for t in [645.,665.]:
    for offset in [0.,-.01,.01,-.05,.05,-.2,.2]:
        k=str(t+offset)
        M,w,Z,e=channel(t+offset,n=49200,N=107520)
        X[k]=M
        X[k+'K0.0']=bath(w,Z,0.)
        rows.append(dict(t=k,nodes=len(w),comm=e))
        print(k,e,flush=True)
        assert e<1e-7
np.savez('local.npz',**X)
pd.DataFrame(rows).to_csv('local.csv',index=False)
