"""Reconstruct linear forecasting map from coefficient lists and audit its memory."""
import sys,json,csv
from pathlib import Path
import numpy as np
src=Path(__file__).resolve().parents[1]/'inputs/M1'
def samples(name):
    with np.load(src/(name+'.npz')) as b:
        t=b['events'][0,:,0,:25]
        P=t.copy()
        P[:,1:]-=t[:,:-1]
        v=b['v'][0]
        return np.stack((P[:,:24],v[:,:24]),axis=2).reshape(len(P),48),P[:,1:]
def exact_det(H):
    # Scale each row to integers and use fraction-free Bareiss elimination.
    a=[];scale=1
    for h in H:
        r=[float(x).as_integer_ratio() for x in h];d=max(b for _,b in r)
        a.append([x*(d//y) for x,y in r]);scale*=d
    s=1;old=1
    for j in range(len(a)-1):
        k=next(k for k in range(j,len(a)) if a[k][j])
        if k!=j:a[k],a[j]=a[j],a[k];s=-s
        for i in range(j+1,len(a)):
            for l in range(j+1,len(a)):
                z=a[j][j]*a[i][l]-a[i][j]*a[j][l]
                a[i][l],r=divmod(z,old)
                assert not r
        old=a[j][j]
    return s*a[-1][-1],scale
def calc(out):
    base=json.loads((src/'rules.json').read_text())['A']['Pv']
    W=np.zeros((24,48));m=samples('A_fit_250')[0].mean(axis=0)
    b=[]
    for j,r in enumerate(base):
        v=r['indices'];W[j,v]=r['coef']
        assert all(i<2*(j+1) for i in v)
        b.append(r['base']+sum((m[i]-x)*W[j,i] for i,x in zip(v,r['means'])))
    with np.load(src/'sums.npz') as d:
        assert np.array_equal(W,d['W'])
        assert np.max(abs(m-d['mean']))<1.e-14
        assert np.max(abs(b-d['bias']))<1.e-14
        U=[d['U'+str(n)] for n in range(1,24)]
    det,scale=exact_det(W[8:,:16])
    mod=1000000007
    res=det*pow(scale,-1,mod)%mod
    assert res==json.loads((src/'rank_certificate.json').read_text())['det_mod_p']!=0
    ref={(r['split'],r['model']):float(r['rms_us']) for r in csv.DictReader((src/'guard_A.csv').open())}
    def rms(x):return float(np.sqrt(np.mean(x*x))*1e6)
    data={'cut8_det_mod':res,'modulus':mod}
    with (out/'m1_capacity.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow('split k rmse_us ref_us delta_us after_1_us diff_from_full_us max_gap_us'.split())
        for split,name in [('select','A_select_250'),('test','old_A_test_250'),('transfer','old_A_transfer_250')]:
            X,y=samples(name); X-=m
            full=X@W.T+np.array(b)
            scores=[];diffs=[]
            for k in range(17):
                # Projection in full output coordinates, no reuse of Machine.tick.
                z=np.zeros_like(full);pred=np.zeros_like(full)
                for j in range(24):
                    z[:,j:]+=X[:,2*j:2*j+2]@W[j:,2*j:2*j+2].T
                    pred[:,j]=z[:,j]+b[j]
                    if j<23:
                        basis=U[j][:,:k]
                        z[:,j+1:]=z[:,j+1:]@(basis@basis.T)
                e=pred-y;err=rms(e);tail=rms(e[:,1:]);delta=rms(pred-full)
                measured=ref.get((split,'k'+str(k)))
                diff=err-measured if measured is not None else None
                if diff is not None:assert abs(diff)<1e-6;diffs.append(abs(diff))
                wr.writerow([split,k,err,measured,diff,tail,delta,float(np.max(abs(pred-full))*1e6)])
                scores.append([err,tail,delta])
            if split!='select':assert abs(ref[split,'Pv']-rms(full-y))<1e-6
            peak=max(diffs,default=0)
            caps=[next(i for i,v in enumerate(scores) if v[j]<=1.01*scores[-1][j]) for j in range(2)]
            if split=='select':selected=caps
            data[split]={'N':len(y),'min_loss_k':int(np.argmin(np.array(scores)[:,0])),
                'retrospective_1pct_k':caps,'frozen_k_from_select':selected,'full':scores[-1],
                'max_abs_diff_from_file_us':peak,
                'chosen_full_and_after_1':[scores[k][j] for j,k in enumerate(selected)],
                'relative_excess_pct':[100*(scores[k][j]/scores[-1][j]-1) for j,k in enumerate(selected)],
                'k7':scores[7]}
    (out/'m1_summary.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data,indent=2))
if __name__=='__main__':calc(Path(sys.argv[1]))
