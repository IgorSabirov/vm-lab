"""Closed-window phase forecasts for the 906 metronome readouts. Run from this directory."""
import csv
import numpy as np
from pathlib import Path
IDs=np.r_[11:19,33:37,41:49]
f=np.genfromtxt('input/frames.csv',names=True,delimiter=',')
timer=f['timer_s']
X={k:np.array([f[k+str(i)] for i in IDs]).T for k in ['w','alt']}
B=f['board']-(f['fixedL']+f['fixedR'])/2
F=f['fixedL']-f['fixedR']
def frequency(s):
    ix=timer<10
    h=np.hanning(ix.sum()); z=s[ix]-np.average(s[ix],weights=h,axis=0)
    grid=np.arange(.4,2.7001,.001)
    ft=(np.exp(-2j*np.pi*np.outer(grid,timer[ix]))*h)@z
    return np.round(grid[(abs(ft)**2).sum(axis=1).argmax()],3)
def fit(stream='w',width=3):
    x=X[stream]; f0=frequency(x)
    data=np.column_stack((x,B,F))
    ends=np.arange(width,222.00001,width)
    C=[]; lengths=[]
    for end in ends:
        idx=(timer>=end-width)&(timer<end)
        u=timer[idx]-end+width/2
        h=np.gradient(u)*np.cos(np.pi*u/width)**2
        th=u*(2*np.pi*f0)
        D=np.column_stack((np.ones(len(u)),np.cos(th),np.sin(th)))
        co=np.linalg.lstsq(D*np.sqrt(h[:,None]),data[idx]*np.sqrt(h[:,None]),rcond=None)[0]
        C.append(co[1]-1j*co[2]);lengths.append(len(u))
    C=np.array(C);assert np.min(abs(C[:,:-2]))>1e-9
    return ends,unit(C[:,:-2]),C[:,-2],C[:,-1],np.array(lengths),C[:,:-2],f0
def unit(y):return y/np.maximum(1.e-14,abs(y))
def arg(z):return np.angle(z,deg=True)
def wrap(y):return (y+180)%360-180
def centered(y):return y-y.mean(axis=-1,keepdims=True)
def increments(z):
    raw=z[1:]*z[:-1].conj()
    m=raw.mean(axis=1,keepdims=True)
    return arg(raw*m.conj()),abs(m[:,0])
def channels(z,b,f):
    d,confidence=increments(z)
    with0=np.vstack((np.zeros((1,z.shape[1])),d))
    G=centered((z.sum(1,keepdims=True)-z)*z.conj()/(z.shape[1]-1))
    A=centered(b[:,None]*z.conj())
    H=centered(f[:,None]*z.conj())
    D=np.stack((with0,G.imag,G.real,A.imag,A.real,H.imag,H.real),-1)
    return D,d,confidence
MODELS={'zero':[],'hold':[0],'self':[0],'group':[0,1,2],'board':[0,3,4],'both':[0,1,2,3,4],'sham':[0,1,2,5,6],'G_only':[1,2],'B_only':[3,4]}
def score(v):return abs(wrap(v))
def predict(ends,z,b,f):
    D,delta,confidence=channels(z,b,f)
    for k in range(len(z)-2):
        if ends[k]<30:continue
        # Training example j uses observations through j, outcome j+1 -> j+2.
        # The oldest raw window in it is j-1, which starts at ends[j]-2*width.
        j=np.arange(1,k-1)
        j=j[ends[j]-2*ends[0]>=10]
        assert j.size and j[-1]+2<=k and np.all(ends[j-1]-ends[0]>=10)
        y=delta[j+1].ravel()
        truth=delta[k+1]
        predictions={}; weights={}
        for name,ind in MODELS.items():
            w=np.zeros(7)
            if name=='hold':w[0]=1.
            elif name!='zero':
                A=D[j][:,:,ind].reshape(-1,len(ind))
                w[ind]=np.linalg.lstsq(A,y,rcond=None)[0]
            predictions[name]=wrap(D[k]@w);weights[name]=w
        yield k,j,truth,predictions,weights,confidence[k+1]
def write(name,header,it):
    with open(name+'.csv','w',newline='') as file:
        c=csv.writer(file);c.writerow(header.split())
        for row in it:c.writerow([round(float(x),8) if isinstance(x,(float,np.floating)) else x for x in row])
def measure():
    # Common rotations, individual step and additive constant phase controls.
    rng=np.random.default_rng(906)
    shared=np.exp(1j*rng.normal(size=(60,1)))*np.ones((1,20))
    assert abs(increments(shared)[0]).max()<1e-8
    shared[20:,0]*=np.exp(1j*np.pi/4)
    y=increments(shared)[0];assert abs(y[19,0]-y[19,1]-45)<1.e-8 and np.count_nonzero(abs(y)>1e-8)==20
    states=[];data=[];metrics=[];coeff=[];events=[];grouped=[];timeloss=[]
    for stream in ['w','alt']:
        for width in [3,2,4,5]:
            ends,z,b,sh,n,raw,f0=fit(stream,width)
            D,d,c=channels(z,b,sh)
            ref=z.mean(axis=1);offset=arg(z*ref[:,None].conj())
            i,j=np.triu_indices(len(IDs),1);dist=abs(arg(z[:,i]*z[:,j].conj()))
            for k,end in enumerate(ends):
                sample=[stream,width,end,f0,n[k],abs(ref[k]),abs(z[k,:8].mean()),abs(z[k,-8:].mean()),abs(b[k]),abs(sh[k]),arg(b[k]*ref[k].conj()),np.median(dist[k]),(dist[k]<=30).sum(),(dist[k]>=150).sum(),c[k-1] if k else '']
                states.append(sample)
                if width==3:
                    for a,id_ in enumerate(IDs):
                        data.append([stream,end,id_,raw[k,a].real,raw[k,a].imag,offset[k,a],D[k,a,0] if k else '',*D[k,a,1:]])
            batch=list(predict(ends,z,b,sh))
            last=np.array([ends[o[0]] for o in batch])
            y=np.array([o[2] for o in batch])
            losses={nm:score(np.stack([o[3][nm] for o in batch])-y) for nm in MODELS}
            for k,J,truth,p,w,con in batch:
                for name in MODELS:coeff.append([stream,width,ends[k],name,len(J)*20,*w[name]])
                for a,id_ in enumerate(IDs):events.append([stream,width,ends[k],ends[k+1],ends[k+2],id_,truth[a],*[p[nm][a] for nm in MODELS]])
            for period,mask in [('all',last>0),('forming',last<100),('late',last>=100)]:
                for nm in MODELS:
                    v=losses[nm][mask];diff=v-losses['group'][mask]
                    row=[stream,width,period,nm,mask.sum(),v.size,v.mean(),np.median(v),np.sqrt((v**2).mean()),(diff.mean(1)<0).sum(),(diff.mean(0)<0).sum()]
                    metrics.append(row)
            for a,id_ in enumerate(IDs):grouped.append([stream,width,id_,*[losses[nm][:,a].mean() for nm in MODELS]])
            for a,h in enumerate(last):timeloss.append([stream,width,h,*[losses[nm][a].mean() for nm in MODELS]])
            print(stream,width,'freq',f0,'min confidence',round(min(c),3),'batches',len(batch))
            for period in ['all','forming','late']:
                print(period,' '.join(nm+'=%.3f'%next(row[6] for row in metrics if row[:4]==[stream,width,period,nm]) for nm in MODELS))
    write('summary','signal sec period model blocks n MAE_deg median_deg RMSE_deg blocks_better_than_group devices_better_than_group',metrics)
    write('states','signal sec end_s f0 nframes R Rfront Rback B_px sham_px board_rel_deg median_pair_deg near_30 far_150 rotation_coherence',states)
    write('angles','signal end_s id Re Im group_error_deg previous_deg Gsin Gcos Bsin Bcos Fsin Fcos',data)
    write('parameters','signal sec decision_s model training_count beta_self Gsin Gcos Bsin Bcos Fsin Fcos',coeff)
    labels=' '.join(MODELS)
    write('predictions','signal sec decision_s from_end_s to_end_s id actual_deg '+labels,events)
    write('loss_by_id','signal sec id '+labels,grouped)
    write('loss_by_window','signal sec decision_s '+labels,timeloss)
if __name__=='__main__':measure()
