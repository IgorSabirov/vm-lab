"""Evaluate locked rules. Finite-sample oracles below are not predictors."""
from learner import BASE,read,predict_b,key
from stream import load_machine,predict
import numpy as np
import csv,json,hashlib
from collections import defaultdict
out=BASE/'results';out.mkdir(exist_ok=True)
def write(name,rows):
    with open(out/name,'w') as f:
        w=csv.writer(f);w.writerows(rows)
def rms(a):return float(np.mean(np.asarray(a)**2)**.5)
def boot(a,b,strat=False):
    a=np.reshape(a,(len(a),-1));b=np.reshape(b,(len(b),-1))
    assert a.shape==b.shape
    rng=np.random.default_rng(12300)
    size=len(a)
    if strat:
        k=size//2
        idx=np.column_stack([rng.integers(0,k,(2000,k)),k+rng.integers(0,k,(2000,k))])
    else:idx=rng.integers(0,size,(2000,size))
    z=np.sqrt(np.mean(np.mean(a*a,axis=1)[idx],axis=1)/np.mean(np.mean(b*b,axis=1)[idx],axis=1))
    return np.quantile(z,[.025,.975]).tolist()
def direct(series,rules):
    # A running device stores only values that still have a use in a future rule.
    keep={};final={j:i for i,r in enumerate(rules) for j in r['indices']}
    ans=[];lengths=[]
    for i,r in enumerate(rules):
        for j in [2*i,2*i+1]:
            if j in final:keep[j]=series[:,i,j%2]
        val=np.full(len(series),r['base'])
        for col,avg,w in zip(r['indices'],r['means'],r['coef']):
            assert col//2<=i
            val+=w*(keep[col]-avg)
        ans.append(val)
        keep={j:u for j,u in keep.items() if final[j]>i}
        lengths.append(len(keep))
    return np.array(ans).T,lengths
def split_A(z,models,m):
    preds={};lens={}
    for k,rules in models.items():
        preds[k],lens[k]=direct(z,rules)
    preds['repeat']=z[:,:-1,0]
    for k in range(17):
        preds['k'+str(k)]=predict(z,m,k)
    return preds,lens
def score_A(models):
    m=load_machine()
    summary={};qr=[['series','capacity','fit_selection_rms_us','rms_us','mae_us','max_abs_us']]
    for s in ['test','transfer']:
        z=read('A',s);preds,lens=split_A(z,models,m);y=z[:,1:,0]
        np.savez_compressed(out/f'A_{s}_predictions.npz',target=y,**preds)
        total={};er={k:(p-y)*1e6 for k,p in preds.items()}
        for name,e in er.items():
            total[name]={'rmse_us':rms(e),'mae_us':float(np.mean(abs(e))),'worst_us':float(abs(e).max())}
            if name.startswith('k'):
                i=int(name[1:]);qr.append([s,i,m['mse_select'][i]**.5*1e6,*total[name].values()])
        for name,b in [('Pv','currentPv'),('P','currentP'),('k14','currentPv')]:
            total[name].update(ratio=rms(er[name])/rms(er[b]),ratio_boot=boot(er[name],er[b]),
                  wins_prep=int((np.mean(er[name]**2,axis=1)<np.mean(er[b]**2,axis=1)).sum()),
                  wins_pos=int((np.mean(er[name]**2,axis=0)<np.mean(er[b]**2,axis=0)).sum()))
        total['exact_check_s']=float(abs(preds['k16']-preds['Pv']).max())
        assert total['exact_check_s']<1e-12
        summary[s]=total
        table=[['n','forecast_tick','registers_read_Pv','retained_raw_Pv','retained_linear','retained_chosen','inputs_Pv','inputs_P']+[name+'_rms_us' for name in er]]
        for i in range(24):
            table.append([i+1,i+2,len(models['Pv'][i]['indices']),lens['Pv'][i],min(2*i+2,23-i),min(int(m['chosen']),2*i+2,23-i),
                          ' '.join(models['Pv'][i]['inputs']),' '.join(models['P'][i]['inputs'])]+[rms(e[:,i]) for e in er.values()])
        write('A_'+s+'_ticks.csv',table)
    write('A_capacity.csv',qr)
    ref=read('A','test',125)
    conv=[['step_us','Pv_rms_us','currentPv_rms_us','P_rms_us','currentP_rms_us','max_period_shift_to_finest_ns','max_prediction_shift_to_finest_ns']]
    for step in (500,250,125):
        z=read('A','test',step)[:32]
        preds,_=split_A(z,models,m)
        conv.append([step]+[rms(preds[k]-z[:,1:,0])*1e6 for k in ['Pv','currentPv','P','currentP']]+
                    [np.max(abs(z[:,:,0]-ref[:,:,0]))*1e9,np.max(abs(preds['Pv']-direct(ref,models['Pv'])[0]))*1e9])
    write('A_steps.csv',conv)
    return summary
def groups(indices,fn):
    d=defaultdict(list)
    for i in indices:d[fn(i)].append(i)
    return list(d.values())
def loss(y,classes):
    return sum(float(np.sum((y[ii]-y[ii].mean())**2)) for ii in classes),max(float(np.ptp(y[ii])/2) for ii in classes)
def oracle(hist,Y,twin=False):
    # Additional analysis. Min over fixed and adaptive trigger times, conditional on the empirical test set.
    # Objective coordinates SSE and max loss are optimised separately.
    N=Y.shape[1];cert=[];full=[]
    for a in range(6):
        y=Y[0 if twin else a]
        sets=groups(range(N),lambda i:hist[a][i]);full.append(sets)
        s,b=loss(y,sets);worst=max(sets,key=lambda ii:np.ptp(y[ii]))
        lo=worst[int(np.argmin(y[worst]))];hi=worst[int(np.argmax(y[worst]))]
        cert.append([a,len(sets),float(np.sqrt(s/N)*1e9),b*1e9,lo,hi,float(y[lo]),float(y[hi])])
        for i in range(N):assert hist[a][i][:a]==hist[0][i][:a]
    def solve(idx,n):
        if n==6:return loss(Y[0],[idx])
        fire=loss(Y[0 if twin else n],groups(idx,lambda i:hist[n][i]))
        wait=[solve(part,n+1) for part in groups(idx,lambda i:hist[0][i][n])]
        return min(fire[0],sum(v[0] for v in wait)),min(fire[1],max(v[1] for v in wait))
    best=[solve(part,1) for part in groups(range(N),lambda i:hist[0][i][0])]
    return cert,[np.sqrt(sum(v[0] for v in best)/N)*1e9,max(v[1] for v in best)*1e9]
def score_B(models):
    summary={}
    cert=[['family','target','step_us','action','full_log_classes','oracle_rmse_ns','minimax_ns','i_low','i_high','lo_s','hi_s']]
    ct=[['family','step_us','action','changed_histories_to_finest','max_change_target_ns','rms_perturbation_ns','max_perturbation_ns']]
    table=[['family','step_us','target','mode','action','mask','unseen','rmse_ns','max_abs_ns','ratio','boot_ratio_lo','boot_ratio_hi']]
    raw=[['family','target','mode','prep_id','s','action','mask','y_s','prediction_s','error_ns','P7_zero_s','P7_action_s','full_journal']]
    for f in ('near','wide'):
        summary[f]={}
        ref,yr=read(f,'test',125)
        x=np.load(BASE/'data'/f'{f}_test_250.npz')['x'][:,1]
        for h in [500,250,125]:
            histories,Y=read(f,'test',h)
            for a in range(6):
                ct.append([f,h,a,sum(b!=c for b,c in zip(histories[a],ref[a])),np.max(abs(Y[a]-yr[a]))*1e9,rms(Y[a]-Y[0])*1e9,np.max(abs(Y[a]-Y[0]))*1e9])
            for t in ['own','twin']:
                cert0,best=oracle(histories,Y,t=='twin')
                for row in cert0:cert.append([f,t,h,*row])
                cert.append([f,t,h,'adaptive','',*best,'','','',''])
                results={'oracle_full_log_adaptive_ns':best};errs={}
                for name in ['passive','choice','forced']:
                    r=models[f][t][name];a=r['action']
                    y=Y[a if t=='own' else 0]
                    p,num=predict_b(histories[a],r)
                    err=errs[name]=(p-y)*1e9
                    b=boot(err,errs['passive'],f=='near')
                    ratio=rms(err)/rms(errs['passive'])
                    stats=dict(action=a,mask=r['mask'],unseen=num,rmse_ns=rms(err),max_abs_ns=float(abs(err).max()),ratio=ratio,ci=b,
                       own_effect_rms_ns=rms(Y[a]-Y[0])*1e9,oracle_rmse_ns=cert0[a][2],minimax_ns=cert0[a][3],classes=cert0[a][1])
                    table.append([f,h,t,name,a,r['mask'],num,rms(err),abs(err).max(),ratio,*b])
                    results[name]=stats
                    if h==250:
                        for i in range(len(x)):
                            raw.append([f,t,name,i,x[i],a,r['mask'],y[i],p[i],err[i],Y[0,i],Y[a,i],str(histories[a][i])])
                if h==250:summary[f][t]=results
    write('B_bounds.csv',cert);write('B_steps.csv',ct);write('B_scores.csv',table);write('B_predictions.csv',raw)
    return summary
if __name__=='__main__':
    r=json.load(open(BASE/'freeze/rules.json'))
    res={'A':score_A(r['A']),'B':score_B(r['B'])}
    (out/'scores.json').write_text(json.dumps(res,indent=2))
    for f,d in res['A'].items():
        for k in ('Pv','currentPv','P','currentP','repeat','k14','exact_check_s'):print(f,k,d[k])
    for f,d in res['B'].items():
        for t,rr in d.items():
            for n in ('choice','passive','oracle_full_log_adaptive_ns'):print(f,t,n,rr[n])
