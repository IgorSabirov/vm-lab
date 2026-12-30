import csv,itertools,sys
from pathlib import Path
from collections import Counter
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'source'))
import dense as D
D.law='G'
def read(p):
    with (BASE/p).open()as f:return list(csv.DictReader(f))
def save(p,rows):
    with (BASE/p).open('w') as stream:
        tab=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n')
        tab.writeheader();tab.writerows(rows)
def start(w):return D.parse(''.join('09'+c+'6'for c in w))
def centre(z):
    a={};b={}
    for m,i,j in z:
        if i!=None and i%3==1:a[i]=(m&1)+(m>>1&2)
        if j!=None and j%3==1:b[j]=(m>>1&1)+(m>>2&2)
    return ''.join(str(x[j])for x in (a,b)for j in sorted(x))
def shift(x,t):return ''.join(str(1+(int(c)-1+t)%3)for c in x)
def cy(z):
    w=tuple((m,i if i is not None else -1,j if j is not None else -1)for m,i,j in z)
    return min(w[t:]+w[:t]for t in range(len(w)))
def simulate(w,s,skip=False):
    z=start(w);c=centre(z);d=len(w);ex=0;ok=[True];frames=[z];col=[c]
    for j in range(1,47):
        before,y=D.step(z,s)
        if skip and j==(3 if s<0 else 4):
            assert len(D.I(before))>len(before)
            y=before if s<0 else D.L(D.Q(before,1),1)
        z=y;frames.append(z)
        if not ex and len(z)!=d*(3 if (j*s)%3==2 else 4):ex=j*s
        col.append(centre(z));ok.append(col[-1]==shift(c,j*s))
    miss=next((j*s for j in range(24,47)if not ok[j]),0)if ok[23] else None
    first=next((j*s for j in range(1,47)if not ok[j]),0)
    return dict(centres=w,d=d,s=s,exit46=ex,first_mismatch=first,phase23=int(ok[23]),first_after23=miss,
                phase46=int(ok[46]),second=int(col[46]==shift(col[23],s*23))),frames
def studies():
    a=[];control=[];details=[];lifts=[]
    seeds=sorted({r['word'][2]+r['word'][6]for r in read('reference/certificates.csv')})
    seeds=sorted(set(seeds+[w[::-1]for w in seeds]))
    assert len(seeds)==10
    for s in (-1,1):
        for w in seeds:
            u,X=simulate(w,s);a.append(dict(method='original',seed=w,**u))
            for d in [4,6,8]:
                v,Y=simulate(w*(d//2),s)
                for x,y in zip(X,Y):
                    assert len(y)==len(x)*d//2
                    assert centre(y)==centre(x)[:2]*(d//2)+centre(x)[2:]*(d//2)
                assert v['first_after23']==u['first_after23']
                a.append(dict(method='tile',seed=w,**v))
            for d in [5,6]:
                for g in range(d-1):
                    ww=w[0]+'F'*g+w[1]+'F'*(d-2-g)
                    v,Y=simulate(ww,s)
                    a.append(dict(method='append'if not g else 'separate',seed=w,**v))
            # Alternative continuation of a motif via an odd prefix of the infinite periodic word.
            v,Y=simulate((w*3)[:5],s)
            a.append(dict(method='truncate',seed=w,**v))
        for w in map(''.join,itertools.product('679BDEF',repeat=2)):
            u,X=simulate(w,s)
            if u['exit46']==0:continue
            q,Y=simulate(w,s,True)
            assert all(cy(Y[h+6])==cy(X[h]) for h in range(41))
            assert all(len(X[j])==len(Y[j])for j in range(abs(u['exit46'])))
            control.append(dict(w=w,s=s,cut=u['exit46'],ordinary23=u['phase23'],skip23=q['phase23'],ordinary46=u['phase46'],skip46=q['phase46'],
                            ordinary_second=u['second'],skip_second=q['second'],shift=6))
            for j in (0,1,2,3,4,5,6,7,17,23,24,25,26,27,29,40,46):
                details.append(dict(w=w,s=s,t=s*j,regular=''.join('%X'%m for m,i,k in X[j]),control=''.join('%X'%m for m,i,k in Y[j]),C=shift(centre(X[0]),s*j),actual=centre(X[j]),skip=centre(Y[j])))
    print('lifts',Counter((r['method'],r['d'],r['first_after23'])for r in a if r['s']==-1))
    print('skip',Counter((r['s'],r['ordinary23'],r['skip23'],r['ordinary46'],r['skip46'],r['skip_second'])for r in control))
    save('data/lifts.csv',a);save('data/skip.csv',control);save('data/paths.csv',details)
def ladder():
    P=list(itertools.product([1,2,3],repeat=2))
    U=[(a,b)for a,b in P if a!=b or a==3]
    local=[(p,a,b,v)for p,v in itertools.product([1,3],repeat=2)for a,b in U if (p,b)!=(3,3) and (a,v)!=(3,3)]
    assert len(local)==17
    def mult(A,B):return [[sum(x*y for x,y in zip(row,col))for col in zip(*B)]for row in A]
    M=[[int(a!=b or a==3) for _,b in U]for a,_ in U]
    X=M;out=[]
    for d in range(2,9):
        X=mult(X,M)
        quiet=sum(row[j] for j,row in enumerate(X))
        stable=2*4**d+2*3**d-4*2**d+1
        out.append(dict(d=d,all=9**(3*d),r1=17**d,r2=7**d,r3=quiet,stable=stable,
                        H_false_stable=quiet-stable,min_radius=3*d//2))
    save('data/ladder.csv',out)
    print('H_quiet',sum(r['r3']for r in out),'H false stable',sum(r['H_false_stable']for r in out))
    assert [int(r['both'])for r in read('reference/threshold.csv')[:4]]==[out[0][k]for k in ['all','r1','r2','r3']]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('use assertions')
    ladder();studies()
