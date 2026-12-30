"""Return periods, exact affine certificates, no guessed classification of long runs."""
import sys,csv,itertools,collections
from pathlib import Path
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'source'))
import dense as D, Hybrid_906 as H, induct as J
J.setlaw('G')
LETTERS='679BDEF'
W=['09'+a+'609'+b+'6' for a,b in itertools.product(LETTERS,repeat=2)]
def cy(x):return min(x[k:]+x[:k] for k in range(len(x)))
def tag(x):return tuple((m,-1 if a==None else a,-1 if b==None else b) for m,a,b in x)
def short(w,s):
    x=D.parse(w);u=H.named(tuple(m for m,a,b in x))
    key=cy(tag(x));word=cy(H.word(u));origin=u
    ret=[0,0,0]
    for t in range(1,25):
        x=D.step(x,s)[1]
        u=(H.step if s==1 else H.undo)(u)
        m=cy(H.word(u));assert m==cy(tuple(i[0] for i in x))
        for j,v in enumerate((word==m,cy(tag(x))==key,H.equal(u,origin))):
            if v and not ret[j]:ret[j]=t
    return tuple(ret)
def before(x,s):
    n,y,c=x
    q=[0]*n
    for i in range(12):q[(s*y[i])%n]|=(0,1,4,5)[c[i]]<<(i>=6)
    return cy(tuple(q))
def long(w,s,targets):
    p,x=J.start(w,s);t=0;last=0;maxn=0;events=0
    # Every possible target has co-located occupied A and B, so free skips are safe.
    while True:
        n=x[0]
        if n==8:
            assert not (t and before(x,s) in targets)
            last=t
        maxn=max(maxn,n)
        if t==100000:break
        dt,y,_=J.tick(x,p,s)
        events+=1
        if t+dt>100000:
            if n==8:last=100000
            break
        t+=dt;x=y
    return n,maxn,last,events
def cert(w,s,anchor,r):
    p,x=J.start(w,s);t=0
    for i in range(anchor+r):
        if i==anchor:base=x;ta=t
        dt,x,_=J.tick(x,p,s);t+=dt
    pr=J.prove(base,x,r,p,s)
    assert t-ta==pr['duration0']
    return [w,s,anchor,ta,base[0],r,pr['delta_L'],pr['duration0'],pr['duration_slope'],pr['kappa']]
def save(dest,name,rows):
    with (dest/(name+'.csv')).open('w') as f:csv.writer(f,lineterminator='\n').writerows(rows)
def main(dest):
    dest.mkdir(exist_ok=True,parents=True)
    tab=[['word','sign','period_mask','period_port','period_name','H','length_preI_H','peak_preI','last_preI_L8','iterations']]
    allp=collections.Counter()
    for s in (1,-1):
        targets=set()
        for w in W:
            n,y,c=J.start(w,s)[1]
            assert n==8 and set(y[:6])&set(y[6:])
            targets.add(before((n,y,c),s))
        cache={}
        for w in W:
            ret=short(w,s)
            vals=['']*5
            if not ret[0]:
                v=min(w,w[4:]+w[:4])
                if v not in cache:cache[v]=long(v,s,targets)
                vals=[100000,*cache[v]]
            allp[(s,ret)]+=1
            tab.append([w,s,*ret,*vals])
    print(allp,flush=True)
    save(dest,'periods',tab)
    proofs=[['word','sign','anchor_events','anchor_time','length_preI','blocks','growth','duration','slope','kappa']]
    for c,s,h,r in [('6D',-1,27,14),('9E',-1,27,14),('DE',-1,27,14),('7B',1,50000,660),('DE',1,50000,1361),('69',1,50000,12592)]:
        res=cert('09'+c[0]+'609'+c[1]+'6',s,h,r)
        print(res,flush=True);proofs.append(res)
    save(dest,'certificates',proofs)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else BASE)
