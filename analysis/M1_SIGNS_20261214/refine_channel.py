"""Exploratory uniform grid after the primary and extra tests. Invoke in model7."""
from full import *
X={};rows=[]
for t in np.arange(320.,801.,5.):
    M,w,Z,e=channel(t)
    X[str(t)]=M
    X[str(t)+'K0.0']=bath(w,Z,0.)
    rows.append(dict(t=t,nodes=len(w),comm=e))
    assert e<1e-7
    if t%50==0:print(t,e,flush=True)
np.savez('uniform.npz',**X)
pd.DataFrame(rows).to_csv('uniform.csv',index=False)
