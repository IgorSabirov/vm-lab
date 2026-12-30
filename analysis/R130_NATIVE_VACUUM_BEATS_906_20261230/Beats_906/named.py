"""Control only. Extract labelled sectors and audit with two numberings."""
from source import Hybrid_906 as g
from laws import *
import concurrent.futures as cf
def setup(z):
    n,d,a,b=z
    w=[0]*n;w[d]=a%2+2*(a&2);w[0]|=2*(b%2)+4*(b&2)
    x=g.named(w)
    y=tuple((('atom',2*n-i),m) for i,(u,m) in enumerate(x))
    return x,y
def readback(x):
    n=len(x);i=j=a=b=0
    for k,(u,m) in enumerate(x):
        if m&5:
            assert not a
            a=(m&1)+((m&4)>>1);i=k
        if m&10:
            assert not b
            b=((m&2)>>1)+((m&8)>>2);j=k
    return n,(i-j)%n if a and b else 0,a,b
def audit(n):
    rows=[];samples=[]
    T=2*n if n<=128 else 6
    for label,z in selected(n):
        original=setup(z)
        for s in (1,-1):
            adv,rev=(g.step,g.undo) if s==1 else (g.undo,g.step)
            x,y=original
            t0=0;state=z;evs=[]
            for t in range(1,T+1):
                xx=adv(x);yy=adv(y)
                assert g.equal(rev(xx),x)
                assert g.word(xx)==g.word(yy)
                w,e=shift(state,s)
                assert readback(xx)==w,(label,n,t,s,w,readback(xx))
                assert len(xx)-len(x)==(e>0)-(e<0)
                if e:
                    evs.append(str(s*t)+'/'+str(e))
                    if not t0:t0=t
                if n<=8:samples.append([label,n,s,t*s,g.hx(x),g.hx(xx),e])
                state=w;x=xx;y=yy
            p=predicted(n,label,s)
            assert t0==(p if p<=T else 0),(n,s,label,t0,p)
            rows.append([label,n,family(n),s,T,'full' if n<=128 else 'audit',s*p,s*t0,' '.join(evs),len(x),T,T,T])
    return rows,samples
if __name__=='__main__':
    assert __debug__
    with cf.ProcessPoolExecutor(5)as pool:out=list(pool.map(audit,[*range(1,129),906,1024,4096,9061]))
    rows=[r for a,b in out for r in a]
    write('named.csv','label n parity sign T scope predicted_first measured_first events end_n inverse_ok relabel_ok quotient_ok',rows)
    write('traces.csv','label n sign t prior state event',[r for a,b in out for r in b])
    print('named runs',len(rows),'steps',sum(r[4]for r in rows))
