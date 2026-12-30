from extract import *
def measure():
    v=c.VideoCapture(str(video))
    tr=n.load('trace.npy')
    v.set(c.CAP_PROP_POS_FRAMES,810)
    out=[]
    for row in tr:
        ok,a=v.read()
        assert ok
        b=[]
        for i,(X,Y) in enumerate(zip([57,222,391,552,721,895,1054,1216],[424,433,439,441,439,433,424,411])):
            x0=int(round(X+row[3]));y0=int(round(Y+row[4]))
            B,G,R=n.moveaxis(a[y0-19:y0+23,x0-54:x0+54].astype('f'),-1,0)
            if i in (2,5): w=n.clip(B+G-2*R-180,0,180)*n.clip(G-80,0,70)
            elif i==7: w=n.clip(B+R-2*G-16,0,110)*n.clip(G-140,0,70)*n.clip(217-G,0,25)
            elif i in (1,4): w=n.clip(B+R-2*G-35,0,110)*n.clip(G-100,0,70)
            else: w=n.clip(G+R-2*B-100,0,100)*n.clip(G-158,0,70)
            b.append(-n.sum(n.arange(-54,54)*w)/(w.sum()+1e-5))
        out.append(b)
    n.save('bobs.npy',n.array(out))
if __name__=='__main__':measure()
