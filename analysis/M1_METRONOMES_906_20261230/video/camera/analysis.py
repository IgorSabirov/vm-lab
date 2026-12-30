"""Analyse the bundled measurements, without downloading or decoding the video."""
import csv, numpy as np
from readout import ids,roi,sel
from pathlib import Path
a=np.genfromtxt('frames.csv',delimiter=',',names=True)
t=a['timer_s']
all24=np.stack([a['w%d'%i] for i in roi[:,0]],1)
main=all24[:,sel]
alt=np.stack([a['alt%d'%i] for i in ids],1)
fixed=(a['fixedL']+a['fixedR'])/2
board=a['board']-fixed
base=a['case']-fixed
def arg(z):return np.angle(z,deg=True)
def rel(z,y):return arg(z*np.conj(y))
def norm(z):return z/np.maximum(abs(z),1e-12)
def frequency():
    h=t<10
    v=main[h]; w=np.hanning(len(v))
    F=np.arange(.4,2.701,.001)
    P=(np.exp(-2j*np.pi*np.outer(F,t[h]))*w)@(v-np.average(v,axis=0,weights=w))
    return round(float(F[np.sum(abs(P)**2,axis=1).argmax()]),3),F[abs(P).argmax(0)]
freq,individual=frequency()
def fit(X=main,width=5,f0=freq):
    X=np.column_stack((X,board,base,fixed,a['fixedL']-a['fixedR']))
    tm=np.arange(0,220-width+1e-6,width)+width/2
    out=[]
    for center in tm:
        u=(t-center)/width
        ix=np.abs(u)<.5
        w=np.cos(np.pi*u[ix])**2*np.gradient(t)[ix]
        th=2*np.pi*f0*(t[ix]-center)
        D=np.column_stack((np.ones_like(th),np.cos(th),np.sin(th)))
        q=np.linalg.solve((D.T*w)@D,(D.T*w)@X[ix])
        out.append(q[1]-1j*q[2])
    Y=np.asarray(out)
    z=norm(Y[:,:-4]); m=z.mean(1)
    return tm,z,m,Y[:,-4:],Y[:,:-4]
def drift(z):
    r=(z.sum(1,keepdims=True)-z)/(z.shape[1]-1)
    e=rel(z,r)
    d=rel(z[2:]*r[2:].conj(),z[1:-1]*r[1:-1].conj())
    return e[:-2],d,abs(r[:-2])
def counts(z,lo=.3,hi=.95):
    e,d,r=drift(z)
    w=(r>=lo)&(r<hi)
    u=w&(abs(e)>30)&(abs(e)<=150)
    return [int((e[mask]*d[mask]<0).sum()) if k==0 else int(mask.sum()) for mask in (w,u,u&(e>0),u&(e<0)) for k in [0,1]]
def save(name,header,rows):
    with open(name,'w',newline='') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        for row in rows:
            w.writerow([round(float(item),8) if isinstance(item,(np.floating,float)) else item for item in row])
def report():
    tm,z,m,V,P=fit(); r=abs(m)
    _,ctrl,cm,_,_=fit(alt)
    e,d,rh=drift(z)
    med=np.median(abs(rel(z,m[:,None])),axis=1)
    F=z[:,:8].mean(1); L=z[:,-8:].mean(1)
    print('freq',freq,individual.round(3),'main/alt diff, median & p90',np.percentile(abs(rel(z,ctrl)),[50,90]).round(2))
    take=[0,3,7,8,10,12,15,16,17,19,20,21,24,26,27,30,43]
    print('t R front back front-back offset median board phase B alt')
    for i in take:print(*np.round([tm[i],r[i],abs(F[i]),abs(L[i]),rel(F[i],L[i]),med[i],abs(V[i,0]),rel(V[i,0],m[i]),abs(cm[i])],3))
    save('windows.csv','center_s R20 R20_control R24 R_front R_rear delta_front_rear_deg median_abs_deg board_amp_px case_amp_px fixed_amp_px fixed_diff_amp_px board_phase_deg',
         zip(tm,r,abs(cm),abs(fit(all24)[2]),abs(F),abs(L),rel(F,L),med,*abs(V.T),rel(V[:,0],m)))
    save('phase.csv','center_s id local_deg amp group_error_deg alt_local_deg difference_deg',
         ([tm[j],ids[i],arg(z[j,i]),abs(P[j,i]),rel(z[j,i],m[j]),arg(ctrl[j,i]),rel(z[j,i],ctrl[j,i])] for j,i in np.ndindex(z.shape)))
    save('drift.csv','center_s id R_without_i initial_error_deg later_delta_deg toward intermediate_angle',
         ([tm[j],ids[i],rh[j,i],e[j,i],d[j,i],int(d[j,i]*e[j,i]<0),int(30<abs(e[j,i])<=150)] for j,i in np.ndindex(e.shape)))
    rows=[]
    for name,Y,h,f0 in [('main',main,w,freq) for w in [5,4,6,8]]+[('alt',alt,5,freq),('24',all24,5,freq),('low',main,5,freq-.05),('high',main,5,freq+.05)]:
        zz=fit(Y,h,f0)[1]
        for lo,hi in [(0,.3),(.3,.95),(.95,1.01),(0,1.01)]:
            row=[name,h,f0,lo,hi,*counts(zz,lo,hi)]
            rows.append(row)
            if (name=='main' and h==5) or lo==.3:print(*row)
    save('controls.csv','variant window_s freq_Hz minR maxR n_toward n_all mid_toward mid_all leading_toward leading_all lagging_toward lagging_all',rows)
    for lo,hi in [(0,.3),(.3,.95),(.95,1.01)]:
        w=(rh>=lo)&(rh<hi)
        for k in (w,w&(abs(e)>30)&(abs(e)<=150)):
            print('Rmin',lo,'trials, misses, instruments, times, med',k.sum(),(k&(e*d>=0)).sum(),k.any(0).sum(),k.any(1).sum(),round(float(np.median(-d[k]*np.sign(e[k]))),2))
    print('board metrics',np.percentile(a['board_fit'],[1,50,99]),np.corrcoef(r,abs(V[:,0]))[0,1])
    print('front/back .95 from',*[next(tm[i] for i in range(len(tm)) if min(abs(c[i:]))>=.95) for c in [F,L,m]])
if __name__=='__main__':report()
