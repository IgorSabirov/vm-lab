import cv2 as c, numpy as n, sys, hashlib
from pathlib import Path
c.setNumThreads(1)
video=Path(sys.argv[1] if len(sys.argv)>1 else 'mes32.mp4')
assert hashlib.sha256(video.read_bytes()).hexdigest()=='242d2cc9e5ec479bdcbf0ca8a1874d22d5f3c71b8b41022dcb56b8c9b83c0e96'
# Row labels from front, positions at frame 960
x=n.array([[60,222,390,550,718,887,1046,1206],[101,250,408,557,716,866,1023,1167],[138,278,423,565,707,854,994,1133],[169,300,441,570,702,841,974,1099]])
y=n.array([[258,265,274,275,274,268,257,245],[218,226,232,232,230,226,215,205],[180,185,193,192,191,186,176,169],[145,151,157,156,155,151,143,136]])
def shift(a,b,x1,y1,x2,y2,m=14):
    tmp=a[y1:y2,x1:x2]
    r=c.matchTemplate(b[y1-m:y2+m,x1-m:x2+m],tmp,c.TM_CCOEFF_NORMED)
    _,val,_,(i,j)=c.minMaxLoc(r)
    def refine(i,r):
        if 0<i<2*m:
            a,b,d=map(float,r[i-1:i+2])
            return (a-d)/(2*(a-2*b+d)+1e-9)
        return 0.
    return i-m+refine(i,r[j]),j-m+refine(j,r[:,i]),val
def run():
    v=c.VideoCapture(str(video))
    def read():return c.cvtColor(v.read()[1],c.COLOR_BGR2GRAY)
    v.set(c.CAP_PROP_POS_FRAMES,960)
    a=read()
    first,last=27*30,105*30
    v.set(c.CAP_PROP_POS_FRAMES,first)
    trace=[]; imgs=[]; clocks=[]; prev=None
    for f in range(first,last):
        b=read()
        clock=b[:99,498:782]>135
        clocks.append(clock[::3,::3])
        chg=0 if prev is None else n.count_nonzero(clock!=prev)
        prev=clock
        mark=(b[5:68,1000:1270]>210).sum()
        reg=n.array([shift(a,b,xx-20,yy-6,xx+20,yy+15) for xx,yy in zip(x.ravel(),y.ravel())])
        dx,dy=n.median(reg[reg[:,2]>.70],axis=0)[:2]
        s=shift(a,b,802,515,1256,570,22)
        fixed=shift(a,b,60,608,345,660,14)
        fixed2=shift(a,b,972,595,1232,641,14)
        trace.append([f,chg,mark,dx,dy,*s,*fixed,*fixed2,*reg.ravel()])
        # 2x downsample; y in [100,480), x in [0,1280)
        crop=c.warpAffine(b,n.float32([[1.,0.,-dx],[0.,1.,-dy-100]]),(1280,380),flags=c.INTER_LINEAR)
        imgs.append(c.resize(crop,(640,190),interpolation=c.INTER_AREA))
    n.save('trace.npy',n.array(trace))
    n.save('gray.npy',n.asarray(imgs))
    n.save('clock.npy',n.asarray(clocks))
if __name__=='__main__':run()
