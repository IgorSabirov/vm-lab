from score import BASE,out,split_A,rms,boot,oracle,predict_b,write
from stream import load_machine
import learner,json
import numpy as np
from pathlib import Path
def moddet(x,p=1000000007):
    def mod(e):
        a,b=float(e).as_integer_ratio()
        return a*pow(b,-1,p)%p
    a=[[mod(v) for v in row] for row in x];det=1
    for i in range(len(a)):
        j=next(j for j in range(i,len(a)) if a[j][i])
        if i!=j:a[i],a[j]=a[j],a[i];det=-det
        det=det*a[i][i]%p
        inv=pow(a[i][i],-1,p)
        for j in range(i+1,len(a)):
            w=a[j][i]*inv%p
            a[j]=[(u-w*v)%p for u,v in zip(a[j],a[i])]
    return det
def readA(s,suffix=250):
    with np.load(learner.BASE/'data'/f'old_A_{s}_{suffix}.npz') as raw:
        v=raw['v'][0];t=raw['events'][0,:,0,:25]
        return np.stack((np.diff(t,axis=1,prepend=0.),v),axis=-1)
def compute(guard=False):
    prefix_out='guard_' if guard else 'DOP_'
    rules=json.load(open(BASE/'freeze/rules.json'))
    new=json.load(open(BASE/'refined/freeze/rules.json'))
    m=load_machine();p=1000000007
    H=m['W'][8:,:16]
    assert H.shape==(16,16)
    det=moddet(H,p)
    assert det
    print('det mod',p,det)
    (out/'rank_certificate.json').write_text(json.dumps({'p':p,'det_mod_p':det,'cut':8,'sigma_min':float(np.linalg.svd(H,compute_uv=False)[-1])},indent=2))
    learner.BASE=BASE/('guard' if guard else 'refined')
    sa=[['split','model','rms_us','mae_us','max_us','relative_to_current_Pv','CI_lo','CI_hi','rms_excluding_first_us','wins_prep_vs_currentPv']]
    convergence=[['batch','family','max_delta_interval_ns','max_delta_prediction_ns','different_full_logs']]
    for s in ['test','transfer']:
        z=readA(s);preds,lens=split_A(z,rules['A'],m);y=z[:,1:,0]
        np.savez_compressed(out/f'{prefix_out}A_{s}_predictions.npz',target=y,**preds)
        errs={k:(p-y)*1e6 for k,p in preds.items()};b=errs['currentPv']
        for k,e in errs.items():
            sa.append([s,k,rms(e),np.mean(abs(e)),np.max(abs(e)),rms(e)/rms(b),*boot(e,b),rms(e[:,1:]),np.sum(np.mean(e**2,axis=1)<np.mean(b**2,axis=1))])
        if s=='test' or guard:
            zs=readA(s,1);pr,_=split_A(zs,rules['A'],m)
            convergence.append(['original','A_'+s,np.max(abs(z[::8,:,0]-zs[:,:,0]))*1e9,np.max(abs(preds['Pv'][::8]-pr['Pv']))*1e9,''])
    write(prefix_out+'A.csv',sa)
    tab=[['batch','family','target','mode','action','stored_cycles','unseen','rmse_ns','max_abs_ns','ratio','boot_lo','boot_hi','perturb_rms_ns','oracle_min_rms_ns','oracle_min_max_ns','classes','adaptive_min_rms_ns','adaptive_min_max_ns']]
    bounds=[['batch','family','target','action','classes','min_rms_ns','min_max_ns','i_low','i_high','lo_s','hi_s']]
    raw=[['batch','family','target','mode','action','i','s','pred_s','actual_s','error_ns','P7_base_s','P7_probe_s','code6_A1','journal']]
    dsets=[]
    for prefix,label,models in [('old_','original',rules['B']),('','fresh',new)]:
        for f in ('near','wide'):
            F=prefix+f
            h,Y=learner.read(F,'test')
            hs,ys=learner.read(F,'test',1)
            with np.load(learner.BASE/'data'/f'{F}_test_250.npz') as z:x=z['x'][:,1]
            mismatch=sum(hh!=ll for j in range(6) for hh,ll in zip(h[j][::8],hs[j]))
            changes=[]
            for t in ('own','twin'):
                cert,dp=oracle(h,Y,t=='twin')
                for row in cert:bounds.append([label,f,t,*row])
                for name in ['passive','choice','forced']:
                    r=models[f][t][name];a=r['action']
                    y=Y[a if t=='own' else 0]
                    pred,o=predict_b(h[a],r)
                    changes.append(max(abs(pred[::8]-predict_b(hs[a],r)[0]))*1e9)
                    e=(pred-y)*1e9
                    if name=='passive':b=e
                    rec=[label,f,t,name,a,'+'.join(str(i+1) for i in range(6) if r['mask']&(1<<i)) or 'none',o,rms(e),np.max(abs(e)),rms(e)/rms(b),*boot(e,b,f=='near'),rms(Y[a]-Y[0])*1e9,*cert[a][2:4],cert[a][1],*dp]
                    tab.append(rec)
                    for i in range(len(x)):
                        raw.append([label,f,t,name,a,i,x[i],pred[i],y[i],e[i],Y[0,i],Y[a,i],h[a][i][5][1],str(h[a][i])])
            convergence.append([label,f,np.max(abs(Y[:,::8]-ys))*1e9,max(changes),mismatch])
    write(prefix_out+'B.csv',tab);write(prefix_out+'bounds.csv',bounds);write(prefix_out+'predictions.csv',raw);write(prefix_out+'convergence.csv',convergence)
if __name__=='__main__':compute()
