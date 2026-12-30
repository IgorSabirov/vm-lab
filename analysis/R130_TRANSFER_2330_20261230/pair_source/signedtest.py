from covers import *
def run(word,s,T=128):
    z=parse(word)
    p=sum(a!=None for m,a,b in z);q=sum(b!=None for m,a,b in z)
    times=[];O=[];H=[];ax=[];bx=[];sizes=[];aa={};bb={};pairs=defaultdict(list);prev=set()
    for t in range(T):
        y,z=step(z,s)
        holds=set()
        for i,(m,a,b) in enumerate(y):
            h=0;o=0
            if a!=None and b!=None:
                if m==(12 if s==1 else 3):
                    holds.add((a,b))
                    continue
                h=int((a,b) in prev)
                o=int(m==(3 if s==1 else 12))
            else:
                v,an,bn=y[(i+1)%len(y)]
                if (m,v)==(1,2):
                    b=bn
                elif (m,v)==(8,4):
                    a=an
                else:continue
                if (m==1)==(s==1):
                    if a in aa or b in bb:
                        assert aa.get(a)!=None and aa[a]==bb.get(b), ('post',word,s,t,a,b,aa,bb)
                        O[aa[a]]-=1
                    continue
                else:h=-1
            j=len(times)
            times.append(t);sizes.append(len(y));O.append(o);H.append(h)
            pairs[a,b].append(j)
            ax.append(None);bx.append(None)
            if a in aa:ax[aa[a]]=j
            if b in bb:bx[bb[b]]=j
            aa[a]=bb[b]=j
        prev=holds
    tiles={}
    for i in range(len(times)):
        l=ax[i];r=bx[i]
        if l==None or r==None:continue
        assert bx[l]==ax[r],(word,s,i,l,r,bx[l],ax[r])
        j=bx[l]
        if j==None: continue
        d=times[j]-times[l]-times[r]+times[i]
        assert d==O[i]+H[j],(word,s,i,l,r,j,d,O[i],H[j],times[:30],O[:30],H[:30])
        tiles[i]=(O[i],H[j])
    for ab,seq in pairs.items():
        for i,j,k in zip(seq,seq[1:],seq[2:]):
            d=times[k]-2*times[j]+times[i]
            x=i;vo=vh=0
            for _ in range(p):
                y=x
                for _ in range(q):
                    o,h=tiles[y];vo+=o;vh+=h
                    y=ax[y]
                x=bx[x]
            assert d==vo+vh and x==j and y is not None
    return len(tiles)
if __name__=='__main__':
    from itertools import product
    n=0
    for L in range(1,5):
        for w in product('0123456789ABCDEF',repeat=L):
            for s in [-1,1]:
                n+=run(''.join(w),s,22)
        print(L,n,flush=True)
