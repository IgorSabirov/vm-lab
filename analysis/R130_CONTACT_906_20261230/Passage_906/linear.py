"""Linear response from the archived native Hessian, with the original discrete switch still present."""
import os,sys,csv,json
from pathlib import Path
import numpy as np
from probe import init,old,parse,step,table,write,origin,other,indices,wrap,rc,N,HERE
os.chdir(HERE)
def spectrum():
    x=init(90816,0,0)[0]
    p=np.zeros((N,3));e=wrap(x[origin]-x[other]);e/=np.linalg.norm(e)
    p[origin]=e;p[other]=-e
    F=lambda r:24*(2*r**-13-r**-7)
    dr=wrap(x[indices[0]]-x[indices[1]])
    norm=np.linalg.norm(dr,axis=1)
    K=np.zeros((N,3,N,3))
    for i,j,u,r in zip(*indices,dr,norm):
        if r>=rc:continue
        ee=np.outer(u,u)/(r*r)
        B=24*(-26*r**-14+7*r**-8)*ee+(F(r)-F(rc))*(np.eye(3)-ee)/r
        K[i,:,i,:]-=B;K[j,:,j,:]-=B;K[i,:,j,:]+=B;K[j,:,i,:]+=B
    K=K.reshape((3*N,3*N))
    lam,V=np.linalg.eigh(K)
    assert max(abs(lam[:3]))<1e-9 and min(lam[3:])>1e-6
    lam[:3]=0
    return lam,V,p.ravel()
def make(n,lam,V,p):
    om=np.sqrt(lam)
    theta=om/8 if n==0 else 2*np.arcsin(om/(2*n))*(n//8)
    # Velocity after j ticks from zero position offset and a velocity impulse.
    P=(np.cos(np.arange(17)[:,None]*theta[None,:])*(p@V))@V.T
    K=P@p
    assert abs(K[0]-2)<1e-11
    return K,P
def predict(n,params,word,mode,K,P):
    seed,s,j=params
    z=[(m,None if a is None else (a-j)%3,b)for m,a,b in parse(word)]
    _,v=init(seed,0,0);raw=P@v.ravel()/1024
    impulses=[];out=[]
    for k in range(1,17):
        if s==1:z=step(z,1)[1]
        i=next(i for i,(_,a,_)in enumerate(z)if a==0)
        m,a,b=z[i];l=m&5;r=(m&10)//2
        enabled=b is not None and l!=r
        free=raw[k-int(s<0)]
        old_sum=sum(K[k-h]*u for h,u in enumerate(impulses,1))
        d=free-old_sum if mode=='memory' else free
        test=-s*d if enabled else d
        impulses.append(d if enabled else 0.)
        swap=bool(enabled and test<0)
        if swap:z[i]=(r+2*l,a,b)
        if s<0:z=step(z,-1)[1]
        out.append(dict(rate=n,mode=mode,seed=seed,sign=s,start=word,k=k,free=free,history=d-free,
                        d=d,test=test,W=int(enabled),R=int(swap),ring=old.text(z),length=len(z),named=str(tuple(old.canon(z)))))
    return out
def main():
    lam,V,p=spectrum();print('spectrum',lam[:5],lam[-1])
    ks=[];series=[];pairs=[]
    for n in [2048,1024,4096,0]:
        K,P=make(n,lam,V,p)
        ks.extend(dict(rate=n,lag=i,response=value)for i,value in enumerate(K))
        for mode in ['memory','free_only']:
            for w,u,j in [('56E80','59E80',1),('539A0','593A0',0)]:
                for s in [1,-1]:
                    for seed in range(90811,90827):
                        a,b=[predict(n,(seed,s,j),word,mode,K,P)for word in (w,u)]
                        series+=a+b
                        t=next((k+1 for k,(x,y) in enumerate(zip(a,b))if k<15 and x['named']==y['named']),0)
                        R=ell=0
                        if t:
                            R=next((k+1 for k in range(t,16)if a[k]['named']!=b[k]['named']),0)
                            ell=next((k+1 for k in range(t,16)if a[k]['length']!=b[k]['length']),0)
                        pairs.append(dict(rate=n,mode=mode,seed=seed,sign=s,w=w,u=u,meet=t,first_R=R,first_length=ell))
    write('kernel.csv',ks);write('linear_cases.csv',pairs)
    write('linear_steps.csv',[x for x in series if x['rate']==2048])
    result={}
    for n in [2048,1024,4096,0]:
        for mode in ['memory','free_only']:
            q=[p for p in pairs if p['rate']==n and p['mode']==mode]
            print(n,mode,[sum(bool(x[k])for x in q)for k in ['meet','first_R','first_length']])
            if n==2048:print([x for x in q if x['first_length']])
            if mode=='free_only':assert all(x['meet']==0 for x in q)
    # Compare only after forecasts are complete.
    d={(int(q['seed']),int(q['sign']),q['start'],int(q['k'])):q for q in table('cold_steps.csv')if q['rate']=='2048' and q['start']!='2D2540'}
    diff=[]
    for n in [2048,1024,4096,0]:
        active=[];errs=[];unlike=set();count=0
        for q in series:
            if q['rate']!=n or q['mode']!='memory':continue
            key=tuple(q[k]for k in ['seed','sign','start','k'])
            b=d[key]
            if any(str(q[k])!=b[k]for k in ['W','R','ring','named']):
                unlike.add(key[:3]);count+=1
                diff.append(dict(rate=n,seed=q['seed'],sign=q['sign'],start=q['start'],k=q['k'],pred=q['ring'],ref=b['ring'],pred_test=q['test'],ref_test=b['test']))
            if q['W']:active.append(abs(q['test']))
            if q['W'] and int(b['W']) and key[:3] not in unlike:errs.append(abs(q['test']-float(b['test'])))
        result[str(n)]=dict(steps_differ=count,branches_differ=len(unlike),min_abs_test=min(active),max_abs_before_diff=max(errs))
    print(result)
    if diff:write('linear_diff.csv',diff)
    Path('linear_stats.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
