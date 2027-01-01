"""Model design. The fitting entry point opens only fit/select splits.
Row numbers do not enter any regressor. Tick numbers index the causal schedule."""
from pathlib import Path
import numpy as np
import json,itertools,csv
BASE=Path(__file__).resolve().parents[1]
def read(f,s,h=250):
    with np.load(BASE/'data'/f'{f}_{s}_{h:g}.npz') as raw:
        v=raw['v'];t=raw['events'][:, :, 0, :v.shape[2]]
        p=np.diff(t,axis=2,prepend=0.)
        if f=='A':
            return np.stack((p[0],v[0]),axis=-1)
        histories=[[journal(row) for row in branch] for branch in raw['events']]
        return histories,p[:,:,6]
def journal(row):
    # Right endpoint included. Only events by the sixth tick are retained.
    logs=[];lo=0.
    for hi in row[0,:6]:
        logs.append(tuple(tuple(np.floor((ch[(ch>lo)&(ch<=hi)]-lo)/(hi-lo)*100+.5).astype(int).tolist()) for ch in row))
        lo=hi
    return tuple(logs)
def feature(j):return ('P' if j%2==0 else 'v')+str(1+j//2)
def select(X,Y,U,W,indices):
    cols=[];trial=[];rema=list(indices)
    # Choose the column with largest partial explained SS at every step.
    # An orthogonal projection residualises every candidate against the current set.
    m=X.mean(axis=0);ys=Y.mean()
    X=X-m;U=U-m; y=Y-ys
    Z=np.zeros((len(y),0))
    while True:
        Z=X[:,cols]
        c=np.linalg.lstsq(Z,y,rcond=None)[0] if cols else np.zeros(0)
        fit=y-Z@c
        pred=ys+U[:,cols]@c
        rule=dict(indices=cols.copy(),inputs=[feature(k) for k in cols],
                  means=m[cols].tolist(),coef=c.tolist(),base=float(ys),
                  mse_select=float(np.mean((pred-W)**2)),mse_fit=float(np.mean(fit**2)))
        trial.append(rule)
        if not rema:break
        R=X[:,rema]
        if cols:
            R=R-Z@np.linalg.lstsq(Z,R,rcond=None)[0]
        norm2=(R*R).sum(axis=0)
        gain=np.divide((R.T@fit)**2,norm2,out=np.zeros(len(rema)),where=norm2>0)
        cols.append(rema.pop(int(np.argmax(gain))))
    return min(trial,key=lambda r:r['mse_select']),trial
def train_a():
    z=read('A','fit');u=read('A','select')
    models={};paths=[]
    for name in ['Pv','currentPv','P','currentP']:
        models[name]=[]
        for n in range(1,25):
            X=z[:,:n].reshape(len(z),-1)
            U=u[:,:n].reshape(len(u),-1)
            indices=range(2*(n-1) if name.startswith('current') else 0,2*n,1 if name.endswith('v') else 2)
            sel,trial=select(X,z[:,n,0],U,u[:,n,0],indices)
            for k,rec in enumerate(trial):
                paths.append([name,n,k,' '.join(rec['inputs']),rec['mse_fit'],rec['mse_select'],int(rec==sel)])
            models[name].append(sel)
    with open(BASE/'freeze/A_learning.csv','w') as stream:
        writer=csv.writer(stream);writer.writerow(['model','n','k','inputs','mse_fit_s2','mse_validation_s2','chosen']);writer.writerows(paths)
    return models

def key(hist,mask):
    return str(tuple(z for j,z in enumerate(hist) if mask & (1<<j)))
def fit_cells(hist,y,mask):
    d={}
    for h,v in zip(hist,y):d.setdefault(key(h,mask),[]).append(v)
    return {'table':{k:float(np.mean(x)) for k,x in d.items()},'default':float(np.mean(y)),'mask':mask}
def predict_b(hist,rule):
    keys=[key(h,rule['mask']) for h in hist]
    return np.array([rule['table'].get(k,rule['default']) for k in keys]),sum(k not in rule['table'] for k in keys)
def train_b():
    models={};paths=[]
    for f in ['near','wide']:
        tr,y=read(f,'fit');val,v=read(f,'select')
        models[f]={}
        for target in ['own','twin']:
            rules=[]
            for a,mask in itertools.product(range(6),range(64)):
                j=a if target=='own' else 0
                r=fit_cells(tr[a],y[j],mask)
                p,o=predict_b(val[a],r)
                r.update(action=a,mse_select=float(np.mean((p-v[j])**2)))
                rules.append(r)
                paths.append([f,target,a,mask,len(r['table']),o,r['mse_select']])
            def rank(r):return r['mse_select'],r['action']!=0,r['mask'].bit_count(),r['action'],r['mask']
            models[f][target]={'choice':min(rules,key=rank),
              'passive':min((r for r in rules if r['action']==0),key=rank),
              'forced':min((r for r in rules if r['action']!=0),key=rank)}
    with open(BASE/'freeze/B_learning.csv','w') as stream:
        writer=csv.writer(stream);writer.writerow(['family','target','action','mask','num_fit_cells','unseen_on_validation','mse_validation_s2']);writer.writerows(paths)
    return models
if __name__=='__main__':
    A=train_a()
    B=train_b()
    with open(BASE/'freeze/rules.json','w') as stream:json.dump(dict(A=A,B=B),stream,indent=2,sort_keys=True)
    for k,m in A.items():
        print(k,'val rms us',1e6*np.mean([r['mse_select'] for r in m])**.5,'widths',[len(r['indices']) for r in m])
    for f,b in B.items():
        for t,ms in b.items():
            print(f,t,[(k,r['action'],r['mask'],len(r['table']),round(1e9*r['mse_select']**.5,4)) for k,r in ms.items()])
