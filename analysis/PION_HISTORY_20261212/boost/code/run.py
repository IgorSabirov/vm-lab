from sim import *
import csv,json,sys,scipy,sklearn
from scipy.stats import ks_2samp,rankdata
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import roc_auc_score
def asjson(obj):
    return json.dumps(obj,indent=2,default=lambda x:x.item(),allow_nan=False)+'\n'
def table(name,d):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(d[0]));w.writeheader();w.writerows(d)
def permtest(yp,yhat,r):
    # equivalent to permuting balanced labels, one fixed control split
    n=len(yp)//2
    ranks=rankdata(yhat)
    observed=roc_auc_score(yp,yhat)
    def auc(v):return (v.sum()-n*(n+1)/2)/(n*n)
    assert abs(auc(ranks[yp==1])-observed)<1e-13
    scores=np.array([auc(r.permutation(ranks)[:n]) for _ in range(999)])
    prob=(1+(abs(scores-.5)>=abs(observed-.5)-1e-14).sum())/1000.
    return observed,prob,scores
def model(j,name,a):
    Np=20000;N=100000
    g=geometry(rng(j,0),Np,a)
    kp=paired(g,1);km=paired(g,-1)
    cp=cm(kp);cn=cm(km)
    for s,k in [(1,kp),(-1,km)]:
        residual.append(dict(model=name,sample='paired',sign=s,n=Np,**check(k,s,g[2])))
    diff=np.abs(cp-cn).max()
    assert diff<1e-8
    selp,seln=accept(kp),accept(km)
    assert np.array_equal(accept(cp),accept(cn))
    np.savez_compressed(out/(name+'_pairs.npz'),lab_plus=kp,lab_minus=km,perm=g[2])
    diag=dict(pair_max_MeV=diff,lab_plus_only=(selp&~seln).sum(),lab_minus_only=(~selp&seln).sum(),
              both=(selp&seln).sum(),neither=(~selp&~seln).sum(),rest_only_one=(accept(cp)^accept(cn)).sum(),rest_both=accept(cp).sum())
    XX=[];P2=[]
    for code,sign in [(1,1),(2,-1)]:
        g=geometry(rng(j,code),N,a)
        k=independent(g,sign)
        residual.append(dict(model=name,sample='independent',sign=sign,n=N,**check(k,sign,g[2])))
        kcm=cm(k)
        P2.append(((3*g[0][:,2]**2-1)*.5).mean())
        X=features(kcm);XX.append(X)
        assert X.shape==(N,len(labels))
        np.savez_compressed(out/(name+('_plus' if sign>0 else '_minus')+'.npz'),lab=k,perm=g[2])
    diag.update(P2mean_plus=P2[0],P2mean_minus=P2[1],P2_expected=a/5)
    tr=N//2
    y=np.repeat([1,0],tr)
    clf=ExtraTreesClassifier(n_estimators=100,max_depth=10,min_samples_leaf=30,random_state=412,n_jobs=4)
    clf.fit(np.concatenate([q[:tr] for q in XX]),y)
    # Fixed order summation of tree outputs for deterministic ranks.
    t=np.concatenate([q[tr:] for q in XX]).astype('float32')
    pred=sum(tree.predict_proba(t)[:,1] for tree in clf.estimators_)/len(clf.estimators_)
    auc,pval,scores=permtest(y,pred,rng(j,3))
    np.savez_compressed(out/(name+'_scores.npz'),scores=pred,truth=y,permuted_auc=scores)
    for i,key in enumerate(labels):
        x,z=XX[0][:,i],XX[1][:,i]
        test=ks_2samp(x,z,method='asymp')
        uni.append(dict(model=name,feature=key,mean_plus=x.mean(),mean_minus=z.mean(),D=test.statistic,p=test.pvalue))
    tests=[v for v in uni if v['model']==name]
    mn=min(tests,key=lambda v:v['p'])
    diag.update(auc=auc,p_perm=pval,AUC_null_025=np.quantile(scores,.025),AUC_null_975=np.quantile(scores,.975),
                test_accuracy=((pred>.5)==y).mean(),min_ks_p=mn['p'],ks_key=mn['feature'],max_ks_D=mn['D'],
                ks_count_rejected=sum(v['p']<=.01/(len(labels)*2) for v in tests))
    print(name,asjson(diag),flush=True)
    return diag

if __name__=='__main__':
    out=Path(sys.argv[1])
    out.mkdir(parents=True,exist_ok=False)
    uni=[];residual=[];tot={}
    for sign in [1,-1]:
        pin,total,W,b=init(sign)
        tot[str(sign)]=dict(pin=pin.tolist(),total=total.tolist(),sqrt_s=W,beta=b,in_cm=bz(pin,-b).tolist())
    (out/'input.json').write_text(asjson(tot))
    results={name:model(j,name,a) for j,(name,a) in enumerate(MODELS.items())}
    (out/'summary.json').write_text(asjson(results))
    table('ks.csv',uni);table('checks.csv',residual)
    print('COMPLETE')

