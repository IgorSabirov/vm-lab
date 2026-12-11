"""Selected SI-unit traces before the hold, during it and after release."""
from experiment import OUT,prepare,latch,run
import numpy as np
out={}
for R,sym in ((70,False),(85,False),(85,True),(480,False)):
    r=R/1000
    s,P,pre,ys=prepare(r,.001,sym)
    for d in (.1,.4):
        t,y,rel=run(latch(s,r,8),r,d*P,.001,8,5)
        t1,y1,_=run(rel,r,120,.001,0,10)
        key=f'R{R}_prepared{int(sym)}_delay{round(100*d)}'
        out[key]=np.column_stack((np.r_[pre,t[:-1],d*P+t1],np.vstack((ys,y[:-1],y1))))
np.savez_compressed(OUT/'traces_SI.npz',**out)
