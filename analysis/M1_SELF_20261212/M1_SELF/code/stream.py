"""Finite-horizon, time-varying, linear predictive memory."""
import numpy as np
from learner import BASE,read
import json,csv
def pack(rules):
    W=np.zeros((24,48));mean=read('A','fit')[:,:24].reshape(-1,48).mean(axis=0)
    bias=np.empty(24)
    for i,r in enumerate(rules):
        W[i,r['indices']]=r['coef']
        assert np.all(W[i,2*i+2:]==0.)
        bias[i]=r['base']+W[i,r['indices']]@(mean[r['indices']]-r['means'])
    return W,mean,bias
def bases(W,x):
    data={}
    for n in range(1,24):
        H=W[n:,:2*n]
        U,s,_=np.linalg.svd(H@x[:,:2*n].T,full_matrices=False)
        data['U'+str(n)]=U[:,:min(H.shape)]
        data['sv'+str(n)]=s[:min(H.shape)]
    return data
class Machine:
    def __init__(self,model,k):
        self.k=k
        self.model=model
        self.n=0
        self.memory=None
    def tick(self,pv):
        i=self.n; n=i+1
        z=self.model
        fresh=(pv-z['mean'][2*i:2*n])@z['W'][i:,2*i:2*n].T
        if i:
            fresh+=self.memory@z['U'+str(i)][:,:self.k].T
        result=z['bias'][i]+fresh[:,0]
        self.memory=(fresh[:,1:]@z['U'+str(n)][:,:self.k]) if n<24 else None
        self.n=n
        return result
def predict(z,model,k):
    obj=Machine(model,k)
    return np.column_stack([obj.tick(z[:,i,:]) for i in range(24)])
def load_machine():
    with np.load(BASE/'freeze/sums.npz') as z:return dict(z)
if __name__=='__main__':
    A=json.load(open(BASE/'freeze/rules.json'))['A']['Pv']
    W,mean,bias=pack(A)
    m=dict(W=W,mean=mean,bias=bias,**bases(W,read('A','fit')[:,:24].reshape(-1,48)-mean))
    u=read('A','select')
    mse=np.array([np.mean((predict(u,m,k)-u[:,1:,0])**2) for k in range(17)])
    np.savez(BASE/'freeze/sums.npz',**m,chosen=int(np.argmin(mse)),mse_select=mse)
    print('k on validation',np.argmin(mse),'rms(us)',np.sqrt(mse)*1e6)
    with open(BASE/'freeze/cuts.csv','w') as f:
        w=csv.writer(f);w.writerow(['n','exact_capacity','sigma_min_W','sigma_max_W','sigma_min_on_train','sigma_max_on_train'])
        for n in range(1,24):
            s=np.linalg.svd(W[n:,:2*n],compute_uv=False)
            t=m['sv'+str(n)]
            w.writerow([n,len(s),s[-1],s[0],t[-1],t[0]])
