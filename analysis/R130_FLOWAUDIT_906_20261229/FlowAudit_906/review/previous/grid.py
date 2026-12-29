"""Exact rectangle test on no-merge intervals of the original cohort."""
import csv,sys,collections
from pathlib import Path
from covers import parse,step,events
dst=Path(sys.argv[1])
def test(word,s,L=256):
    z=parse(word)
    p=sum(a!=None for m,a,b in z)
    q=sum(b!=None for m,a,b in z)
    P=p*q
    times=[];O=[];H=[];ax=[];bx=[];sizes=[];aa={};bb={};pairs=collections.defaultdict(list)
    prev=set()
    for t in range(L):
        y,z=step(z,s)
        assert not any((u[0],v[0]) in ((1,2),(8,4)) for u,v in zip(y,y[1:]+y[:1]))
        holds=set()
        for a,(b,m) in events(y).items():
            if m==(12 if s==1 else 3):
                holds.add((a,b))
                continue
            i=len(times)
            times.append(t);sizes.append(len(y));O.append(int(m==(3 if s==1 else 12)));H.append(int((a,b) in prev))
            pairs[a,b].append(i)
            ax.append(None);bx.append(None)
            if a in aa:ax[aa[a]]=i
            if b in bb:bx[bb[b]]=i
            aa[a]=bb[b]=i
        prev=holds
    tiles={}
    for i in range(len(times)):
        l=ax[i];r=bx[i]
        if l==None or r==None:continue
        assert bx[l]==ax[r],(word,s,i,l,r,bx[l],ax[r])
        j=bx[l]
        if j==None: continue
        d=times[j]-times[l]-times[r]+times[i]
        assert d==O[i]+H[j],(word,s,i,l,r,j,d,O[i],H[j],times[:30])
        tiles[i]=(O[i],H[j])
    triples=eq=neg=ev=ex=0;mn=9999;mx=-9999
    for ab,seq in pairs.items():
        for i,j,k in zip(seq,seq[1:],seq[2:]):
            d=times[k]-2*times[j]+times[i]
            assert sizes[i]-1<=times[j]-times[i]<=sizes[j]+1
            x=i;vo=vh=0
            for _ in range(p):
                y=x
                for _ in range(q):
                    o,h=tiles[y];vo+=o;vh+=h
                    y=ax[y]
                x=bx[x]
            assert d==vo+vh and x==j and y is not None
            assert d>=0 and d<=2*P
            triples+=1;eq+=d==P;ev+=vo;ex+=vh;mn=min(mn,d);mx=max(mx,d)
    return [word,s,p,q,len(times),len(tiles),triples,eq,ev,ex,mn if triples else '-',mx if triples else '-']
if __name__=='__main__':
    with (dst/'grid.csv').open('w')as out, (dst/'runs.csv').open()as inp:
        w=csv.writer(out)
        w.writerow('word sign p q passages cells triples equalP outward_sum hold_sum min max'.split())
        for r in csv.DictReader(inp):
            if r['law']=='G' and r['merges']=='0':
                w.writerow(test(r['word'],int(r['sign'])))
