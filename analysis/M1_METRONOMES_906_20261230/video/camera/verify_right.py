"""Independent measurement of the outer right tip and two blue front bobs.
Run with python verify_right.py /path/to/mes32.mp4 [right.csv]
Coordinates and times refer to the 1280x720, 30 fps MESExperiments-53 clip.
"""
import sys
import numpy as np
import cv2
from scipy.signal import find_peaks

def measure(src):
    c=cv2.VideoCapture(src)
    assert c.isOpened() and c.get(3)==1280 and c.get(4)==720 and abs(c.get(5)-30)<.001
    cv2.setNumThreads(1)
    X,Y=np.meshgrid(np.arange(1186,1266),np.arange(199,256))
    q=((X>=1203)&(Y>=223)&(Y<241))|((X>=1239)&(Y>=230)&(Y<255))
    c.set(cv2.CAP_PROP_POS_FRAMES,27*30)
    rows=[]
    for n in range(27*30,94*30):
        ok,a=c.read()
        assert ok
        if n>27*30 and n<46*30: continue
        g=cv2.cvtColor(a[497:570,786:1278],cv2.COLOR_BGR2GRAY)
        if n==27*30:
            z=g[10:-10,20:-20].copy()
            continue
        score=cv2.matchTemplate(g,z,cv2.TM_CCOEFF_NORMED)
        offset=int(np.unravel_index(score.argmax(),score.shape)[1])-20
        m=cv2.cvtColor(a[199:256,1186+offset:1266+offset],cv2.COLOR_BGR2GRAY)
        S=((m<175)*q*(X-1202)).max()
        if S<6: S=0
        b=[]
        for x,y in [(390,438),(891,433)]:
            v=a[y-21:y+25,x-54+offset:x+54+offset].astype(float)
            w=np.clip(v[:,:,0]+v[:,:,1]-2*v[:,:,2]-180,0,180)*np.clip(v[:,:,1]-80,0,70)
            b.append(float(-np.sum(np.arange(-54,54)*w)/(w.sum()+1e-5)))
        rows.append((n/30,offset,S,*b))
    c.release()
    return np.asarray(rows)

def report(rows):
    t,dx,S,u,v=rows.T
    b=(u+v)*.5
    print('clip_start clip_end phase_deg corr')
    for ta,tb in [(57.3,61.65),(62,66),(66,70),(70,73),(73,76),(77,85),(86,94)]:
        i=(t>=ta)&(t<tb)
        y=S[i]-S[i].mean()
        z=b[i]-b[i].mean()
        h=np.hanning(len(z))
        freq=abs(np.fft.rfft(h*z,4096)).argmax()*30/4096
        f=np.exp(-2j*np.pi*freq*t[i])*h
        print(ta,tb,round(np.angle((y@f)/(z@f),deg=True),2),round(np.corrcoef(y,z)[0,1],3))
    print('signal clip_start clip_end count period_s')
    for name,s in [('right',S),('front',b)]:
        i=np.where((t>=62)&(t<76.1))[0]
        p=i[find_peaks(s[i],distance=8,prominence=22)[0]]
        a0,a1,a2=s[p-1],s[p],s[p+1]
        peaks=t[p]+.5*(a0-a2)/(a0-2*a1+a2)/30
        for ta,tb in [(62,68),(68,73.6)]:
            c=peaks[(peaks>=ta)&(peaks<tb)]
            print(name,ta,tb,len(c),round(np.polyfit(np.arange(len(c)),2*c,1)[0],5))

    print('signal clip_start clip_end min_period_s max_period_s over threshold crossings')
    for name,signals in [('right',[(S,h) for h in (12,20,28,35,42)]), ('front',[(u,0),(v,0)])]:
        for ta,tb in [(62,68),(68,73.6)]:
            estimates=[]
            for s,h in signals:
                for sign in (1,-1):
                    w=(s-h)*sign
                    p=np.where((w[:-1]<0)&(w[1:]>=0))[0]
                    times=t[p]-w[p]/(w[p+1]-w[p])/30
                    c=times[(times>=ta)&(times<tb)]
                    estimates.append(np.polyfit(np.arange(len(c)),2*c,1)[0])
            print(name,ta,tb,round(min(estimates),5),round(max(estimates),5))

if __name__=='__main__':
    rows=measure(sys.argv[1])
    if len(sys.argv)>2:
        np.savetxt(sys.argv[2],rows,delimiter=',',comments='',fmt='%.8f',header='clip_s,board_dx,right_extent,minus_bob_front3,minus_bob_front6')
    report(rows)
