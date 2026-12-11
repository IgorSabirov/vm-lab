import csv,numpy as np
from scipy.signal import find_peaks
from scipy.optimize import minimize_scalar
from spectrum import get,root

def ratio(a):
    return abs(a[0])/np.linalg.norm(a[1:3])
def data_for(rad):
    mod=get(rad)
    print(rad,'P',mod.P,'shadow',mod.shadow, 'neutral',min(abs(mod.mu-1)),flush=True)
    freq=np.arange(.15023,9.0003,.001)
    H=mod(freq); field=['theta','T','R','pivot','pT','pR']
    with (root/'data'/f'spectrum_{rad}.csv').open('w') as f:
        writer=csv.writer(f);writer.writerow(['Hz']+[n+s for n in field for s in ('_re','_im')])
        writer.writerows(np.column_stack([freq,H.view(float)]))
    for q in (0,3):
        A=H[:,q:q+3];rat=abs(A[:,0])/np.linalg.norm(A[:,1:3],axis=1)
        ix=find_peaks(-abs(A[:,0]))[0]
        res=[]
        for i in ix:
            f=freq[i]
            if abs(f*mod.P-round(f*mod.P))<.002:continue
            b=minimize_scalar(lambda x:abs(mod([x])[0,q]),bounds=(f-.001,f+.001),method='bounded',options={'xatol':1e-9})
            val=mod([b.x])[0,q:q+3]
            res.append((20*np.log10(ratio(val)),b.x, abs(val[1]/val[2]),np.angle(val[1]/val[2],deg=True),abs(val[0])))
        print('minima',q,sorted(res)[:12],flush=True)
    print('poles',[(round(np.angle(x)/(2*np.pi*mod.P),5),round(-np.log(abs(x))/(2*np.pi*mod.P),5)) for x in mod.mu],flush=True)
if __name__=='__main__':
    for rad in (70,85):data_for(rad)
