"""Exact local certificates. Unknown exterior common to all four runs."""
from pathlib import Path
from itertools import product
import sys,csv
B=Path(__file__).parent.resolve()
sys.path.insert(0,str(B/'source'))
import dense as D
D.law="G"
def mask(a,b):return '%X'%((a&1)+2*(b&1)+2*(a&2)+4*(b&2))
def cols(z):
    return {('AB'[k],q):((m>>k)&1)+2*((m>>(k+2))&1) for m,a,b in z for k,q in enumerate((a,b)) if q!=None}
def actual(z,ring):
    for i,(m,a,b) in enumerate(z):
        if m in (3,12):yield 'S',a,b
        if i+1==len(z) and not ring:continue
        n,c,d=z[(i+1)%len(z)]
        if (m,n)==(1,2):yield 'M',a,d
        if (m,n)==(8,4):yield 'M',c,b
def diff(four,skip):
    l,r,x,y=map(cols,four)
    assert l.keys()==r.keys()==x.keys()==y.keys()
    return {q:(l[q],r[q]) for q in l if q not in skip and l[q]!=r[q]==x[q]==y[q]}
def crop(x,op,s,ring):
    if op=='L':return [D.L(z,s) for z in x]
    if ring:return [D.I(z) if op=='I' else D.Q(z,s) for z in x]
    assert min(map(len,x))>=3 and all((z[0],z[-1])==(x[0][0],x[0][-1]) for z in x)
    if op=='Q':return [D.Q(z,s)[:-1] if s==1 else D.Q(z,s)[1:] for z in x]
    # Leading 2 or 4 and trailing 1 or 8 cannot merge inward.
    a=int(x[0][0][0] in (2,4));b=int(x[0][-1][0] in (1,8))
    blank=[(0,None,None)]
    return [D.I(blank+z[a:len(z)-b]+blank)[1:-1] for z in x]
def test(w,k,s,r,ring):
    d=len(w);n=3*d
    x=[D.parse(''.join('09'+(mask(a,b) if i==k else v)+'6' for i,v in enumerate(w))) for a,b in [(r,r),(3,r),(r,3),(3,3)]]
    skip={('A',3*k+1),('B',3*k+1)}
    window=99
    def rel(i):return (i-3*k)%n if ring else i-3*k
    if s==1:
        first=1 if r==2 else 2
        above={p:(3,1) if r==1 else (1,3) for p in [('A',2),('B',0)]}
    else:
        first=3 if r==1 else 5
        above={p:(3,2) if r==1 else (2,3) for p in [('A',0),('B',2)]}
    total=4 if s==1 else 5
    for h in range(total):
        q=diff(x,skip)
        seen={}
        for kind,i,j in actual(x[0],ring):
            for side,index in [('A',i),('B',j)]:
                if (side,index) in q:seen[kind,rel(i),rel(j),side]=q[side,index]
        if h==total-1:
            if s>0 and r==1:expect={('S',2,0,p):(1,2) for p in 'AB'}
            elif s>0:expect={('S',3,1,'A'):(2,1),('S',1,(n-1 if ring else -1),'B'):(2,1)}
            else:expect={('S',0,2,p):(r,3) for p in 'AB'}
            assert seen==expect,(w,k,s,r,h,seen,expect)
            if not ring:assert all((z[0],z[-1])==(x[0][0],x[0][-1]) for z in x)
            if s>0:break
        else:assert not seen,(w,k,s,r,h,seen)
        x=crop(x,'I',s,ring)
        if s>0:x=crop(crop(x,'Q',s,ring),'L',s,ring)
        if h+1<=first:
            found={(side,rel(i)):val for (side,i),val in diff(x,skip).items()}
            assert found==(above if h+1==first else {}),(w,k,s,r,h,found,above)
        if s<0 and h+1<total:x=crop(crop(x,'L',s,ring),'Q',s,ring)
        window=min(window,min(map(len,x)))
    return window
def run():
    rows=[]
    for ring,d in [(True,2),(True,3),(True,4),(True,5),(False,5)]:
        k=d//2
        for s,r in product((-1,1),(1,2)):
            cnt=[]
            for subst in product('3679BCDEF',repeat=d-1):
                v=list(subst);v.insert(k,'3' if r==1 else 'C');w=''.join(v)
                if any(c*2 in (w+w[0] if ring else w) for c in '3C'):continue
                cnt.append(test(w,k,s,r,ring))
            print(ring,d,s,r,len(cnt),min(cnt),flush=True)
            rows.append(['ring' if ring else 'open',d,s,r,len(cnt),min(cnt)])
    with (B/'results/patch.csv').open('w',newline='')as out:
        t=csv.writer(out,lineterminator='\n')
        t.writerow(['context','d_or_width','sign','colour','checked','min_kept_before_I_after_first'])
        t.writerows(rows)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('use assertions')
    run()
