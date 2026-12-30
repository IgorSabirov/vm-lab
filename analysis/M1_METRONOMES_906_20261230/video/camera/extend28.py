"""Re-read the extended upper tip signal. python extend28.py path/to/mes32.mp4.
Uses the offsets measured in right.csv. Frame numbers start at zero.
"""
import sys
import numpy as np
import cv2

def recover(src):
    clip,dx,S,u,v=np.loadtxt('input/right.csv',delimiter=',',skiprows=1).T
    frame=np.rint(30*clip).astype(int)
    assert np.all(np.diff(frame)==1)
    cv2.setNumThreads(1)
    c=cv2.VideoCapture(src)
    assert c.isOpened() and c.get(3)==1280 and c.get(4)==720 and abs(c.get(5)-30)<.001
    c.set(cv2.CAP_PROP_POS_FRAMES,int(frame[0]))
    Y,X=np.mgrid[215:261,1203:1276]
    def mask(hi,xmax=1276):
        return ((Y>=223)&(Y<241)|(X>=1239)&(Y>=230)&(Y<hi))&(X<xmax)
    M=np.stack([mask(255,1266),mask(260),mask(259),mask(261)])
    data=[]
    for f,d in zip(frame,dx):
        ok,a=c.read()
        assert ok and 0<=1203+d<1276+d<=1280
        z=cv2.cvtColor(a[215:261,1203+int(d):1276+int(d)],cv2.COLOR_BGR2GRAY)
        b=((z<175)*M*(X-1202)).max(axis=(1,2))
        b[b<6]=0
        data.append(b)
    c.release()
    out=np.array(data)
    assert np.all(out[:,0]==S), 'Different decode or registration in narrow mask'
    np.savetxt('input/edge28.csv',np.column_stack((frame,clip,out[:,1:],S)),
        delimiter=',',fmt=['%d','%.8f','%d','%d','%d','%d'],
        header='frame,clip_s,S_extended,S_y259,S_y261,S_original',comments='')
if __name__=='__main__':recover(sys.argv[1])
