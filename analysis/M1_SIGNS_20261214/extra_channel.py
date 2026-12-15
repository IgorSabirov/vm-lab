"""Run in the model7 directory from the previous M1 study. Extra times frozen in EXTRA.md."""
from full import *
store={};checks=[]
for t in [358.,360.,362.]:
    for j in [0,1,2]:
        key=str(t) if j==0 else 'run'+str(j)+'_'+str(t)
        n,N=[(None,None),(24960,56800),(26300,63360)][j]
        M,w,Z,e=channel(t,n=n,N=N)
        store[key]=M
        for T in [0.,1e-9,300.]:
            store[key+'K'+str(T)]=bath(w,Z,T)
        checks.append(dict(t=t,version=j,n=n,N=len(w)-1,comm=e))
        print(checks[-1],flush=True)
        assert e<1e-8
np.savez('extra128.npz',**store)
pd.DataFrame(checks).to_csv('extra128.csv',index=False)
