from analysis import *
from scipy.signal import find_peaks
def comparisons():
    results=[]
    for what,Y,width in [('base',main,5),('control',alt,5),('extended',all24,5),('short',main,4),('long',main,6),('longer',main,8)]:
        tm,z,m,V,_=fit(Y,width)
        e,d,r=drift(z)
        # e[k] and d[k] use 3 separate windows. Baseline uses e[k]-e[k-1].
        prev=np.roll(d,2,axis=0)
        # The first row lacks a prior window. Reconstruct the second row separately.
        prev[1]=arg(np.exp(1j*np.deg2rad(e[1]-e[0])))
        eb=rel(z[:-2],V[:-2,0,None])
        for low,high in [(0,.3),(.3,.95),(.95,1.01),(0,1.01)]:
            for mid in (0,1):
                use=(r>=low)&(r<high)
                use[0]=False
                if mid:use&=(abs(e)>30)&(abs(e)<=150)
                row=[what,width,low,high,mid,use.sum(),(d[use]*e[use]<0).sum(),(d[use]*prev[use]>0).sum(),(d[use]*eb[use]<0).sum()]
                results.append(row)
                if what=='base' or (low==.3 and not mid): print(*row)
    save('comparison.csv','variant width_s minR maxR middle_only n toward_group keep_drift toward_board',results)
def holdout():
    rt,dx,S,u,v=np.loadtxt('right.csv',delimiter=',',skiprows=1).T
    b=(u+v)/2
    out=[]
    scale=lambda clip: np.interp(clip,a['clip_s'],t)
    for ta,tb in [(57.3,61.65),(62,66),(66,70),(70,73),(73,76),(77,85),(86,94)]:
        ix=(rt>=ta)&(rt<tb)
        y=S[ix]-S[ix].mean(); q=b[ix]-b[ix].mean()
        h=np.hanning(len(q));f=abs(np.fft.rfft(h*q,4096)).argmax()*30/4096
        ker=np.exp(-2j*np.pi*f*rt[ix])*h
        out.append([ta,tb,scale(ta),scale(tb),rel(y@ker,q@ker),np.corrcoef(y,q)[0,1]])
    save('right_phase.csv','clip_start clip_end timer_start timer_end phase_deg correlation',out)
    out=[]; peaks=[]
    for obj,s,channels in [('28',S,[(S,j) for j in (12,20,28,35,42)]),('13_16',b,[(u,0),(v,0)])]:
        ix=np.where((rt>=62)&(rt<76.1))[0]
        p=ix[find_peaks(s[ix],distance=8,prominence=22)[0]]
        l,m,r=s[p-1],s[p],s[p+1]
        times=rt[p]+.5*(l-r)/(l-2*m+r)/30
        peaks.extend([[obj,j,tt,scale(tt)] for j,tt in enumerate(times)])
        for ta,tb in [(62,68),(68,73.6)]:
            seg=times[(times>=ta)&(times<tb)]
            line=lambda z: np.polyfit(np.arange(len(z)),z*2,1)[0]
            ranges=[]
            for chan,level in channels:
                for sign in (1,-1):
                    w=(chan-level)*sign
                    edge=np.where((w[:-1]<0)&(w[1:]>=0))[0]
                    tt=rt[edge]-w[edge]/(w[edge+1]-w[edge])/30
                    ranges.append(line(tt[(tt>=ta)&(tt<tb)]))
            out.append([obj,ta,tb,scale(ta),scale(tb),len(seg),line(seg),min(ranges),max(ranges)])
    save('periods.csv','track clip_start clip_end timer_start timer_end peaks T_peak_s T_min_cross_s T_max_cross_s',out)
    save('peaks.csv','track index clip_s timer_s',peaks)
if __name__=='__main__':
    comparisons();holdout()
