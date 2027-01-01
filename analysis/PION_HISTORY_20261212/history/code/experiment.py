from physics import *
from pathlib import Path
import csv,sys,json
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import roc_auc_score
from scipy.stats import rankdata,ks_2samp
out=Path(sys.argv[1])
hist=json.loads((out/'history.json').read_text())
pin=np.array([hist['inputs'][k] for k in ('AB','BA')])
def write_csv(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def test(x0,x1,j):
    n=len(x0)//2
    y=np.repeat([1,0],n)
    train=np.vstack([x0[:n],x1[:n]])
    evalset=np.vstack([x0[n:],x1[n:]]).astype('float32')
    clf=ExtraTreesClassifier(n_estimators=100,max_depth=10,min_samples_leaf=30,random_state=412,n_jobs=4).fit(train,y)
    pred=sum(t.predict_proba(evalset)[:,1] for t in clf.estimators_)/len(clf.estimators_)
    score=roc_auc_score(y,pred)
    ranks=rankdata(pred)
    r=rng(j,3)
    null=np.array([(r.permutation(ranks)[:n].sum()-n*(n+1)/2)/(n*n) for _ in range(999)])
    p=(1+np.sum(abs(null-.5)>=abs(score-.5)-1e-14))/1000
    np.savez_compressed(out/(model+'_scores.npz'),labels=y,pred=pred,null=null)
    return dict(auc=score,p=p,accuracy=np.mean((pred>.5)==y),null025=np.quantile(null,.025),null975=np.quantile(null,.975))
def validate(k,truth,tag,model):
    a,u,error,runner=reconstruct(k)
    residual=abs(k.sum(1)-[hist['W'],0,0,0]).max()
    err_m=abs(error).max()
    err0=abs(msq(k)).max()
    axis_error=abs(abs(np.sum(u*truth,axis=-1))-1).max()
    checks.append(dict(model=model,series=tag,n=len(k),four_momentum_MeV=residual,m_pi0_MeV=err_m,
                       m2_gamma_MeV2=err0,error_1_absdot=axis_error,second_best_min_MeV2=runner.min()))
    assert max(residual,err_m)<1e-8 and err0<1e-8 and axis_error<1e-9 and np.min(k[:,:,0])>0
    return features(a,u)
checks=[];summary={};diffs=[]
for j,model in enumerate(['SD','iso','phase']):
    m= (model,model) if j<2 else ('phase0','phasepi')
    if j<2:
        paired=[]
        for i,name in enumerate(('AB','BA')):
            k,t=produce(rng(j,0),10000,m[i],pin[i])
            validate(k,t,name+'_matched',model)
            paired.append(k)
        delta=np.max(abs(paired[0]-paired[1]))
        np.savez_compressed(out/(model+'_matched.npz'),AB=paired[0],BA=paired[1])
        assert delta<1e-8
        summary[model]=dict(matched_max=delta)
    else:summary[model]={}
    X=[]
    for i,tag in enumerate(('AB','BA') if j<2 else ('zero','pi')):
        k,t=produce(rng(j,i+1),100000,m[i],pin[i])
        np.savez_compressed(out/(model+'_'+tag+'.npz'),photons=k)
        X.append(validate(k,t,tag,model))
    assert X[0].shape==X[1].shape==(100000,33)
    for i,key in enumerate(labels):
        a,b=X[0][:,i],X[1][:,i]
        ks=ks_2samp(a,b,method='asymp')
        se=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
        row=dict(model=model,feature=key,mean1=a.mean(),mean2=b.mean(),delta=a.mean()-b.mean(),se=se,
             z=(a.mean()-b.mean())/se,ks=ks.statistic,pks=ks.pvalue)
        diffs.append(row)
        if key in ['uy2','zprod1234']:print(row,flush=True)
    summary[model].update(test(*X,j))
    print(model,summary[model],flush=True)
write_csv('checks.csv',checks)
write_csv('observables.csv',diffs)
(out/'summary.json').write_text(json.dumps(summary,indent=2,default=lambda v:v.item())+'\n')

