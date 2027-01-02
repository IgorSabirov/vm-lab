"""Count local words of the first rewrite over a uniform two-nibble ring.
Commuting D through I removes D. No model imports are used.
"""
from fractions import Fraction as F
from collections import Counter
DEN=2**48
merge={(1,2):3,(8,4):12}
expand={u:ab for ab,u in merge.items()}
def color(u,law,s):
    a,b=u&5,u&10
    def shift(v,r):
        if not v:return 0
        if a and b and law=='G':
            c=[r,4*r,5*r]
            return c[(c.index(v)+s)%3]
        return {r:r*4,4*r:r,5*r:5*r}[v]
    return shift(a,1)|shift(b,2)

def score(law,s):
    # A token is (raw word, emitted word) in base 256, upper the low nibble.
    tokens=[]
    for r in range(256):
        tokens.append(((r,),expand.get(r,(r,))))
    for rw,em in merge.items(): tokens.append((rw,(em,)))
    def leg(syms,k):
        x,y=syms[k:k+2]
        if s>0:
            z=(x&0xaa)|(y&0x55)
            return -1 if z>15 else color(z,law,1)
        if x&0x50 or y&0xa0:return -1
        return (color(x&15,law,-1)&5)|(color(y&15,law,-1)&10)
    # Compress raw-token options by prescribed projected masks.
    left=5 if s<0 else 10
    right=15^left
    def proj(em):
        return em if s>0 else color(em&15,law,-1)|(em&240)
    ans=Counter();depths=Counter(); cancelled=[]; fifth=Counter()
    for desired in [(3,),(12,),(1,2),(8,4)]:
        inv={color(i,law,1):i for i in range(16)}
        raw=tuple(inv[x] if s>0 else x for x in desired)
        masks=[left*17]+([255] if len(raw)==2 else [])+[right*17]
        want=[raw[0]&left]+([(raw[0]&right)|(raw[1]&left)] if len(raw)==2 else [])+[raw[-1]&right]
        def extend(i,items,emitted,skip_first=False):
            if i>=len(want):
                assert tuple(leg(emitted,k) for k in range(len(desired)))==desired
                word=tuple(x for item in items for x in item)
                a=int(word[0] in (2,4)); b=int(word[-1] in (1,8))
                d=len(word)+a+b
                assert d<=6
                if d==6:print("depth 6",law,s,desired,items)
                count=255**(a+b)*256**(6-d)
                ans[desired]+=count
                if d==6:
                    # For N=5 left and right excluded precursors belong to the same site.
                    assert a==b==1 and len(word)==4
                    excluded={k for k,l in merge if l==word[0]}|{l for k,l in merge if k==word[-1]}
                    assert len(excluded)==2
                    fifth[desired]+=256-len(excluded)
                else:
                    assert count%256==0
                    fifth[desired]+=count//256
                depths[d]+=count
                if skip_first and leg(expand[word[0]],0) in (3,12):
                    # An earlier daughter of the same input already scored +1.
                    assert len(desired)==2
                    cancelled.append(count)
                return
            for rw,em in tokens:
                if items and (items[-1][-1],rw[0]) in merge: continue
                for off in range(len(em) if not items else 1):
                    piece=em[off:]
                    if all((proj(q)&m)==v for q,m,v in zip(piece,masks[i:],want[i:])):
                        extend(i+len(piece), items+[rw],emitted+piece,skip_first or bool(off))
        extend(0,[],())
    print(law,s,dict(ans),dict(depths))
    up=ans[(3,)]+ans[(12,)]
    down=ans[(1,2)]+ans[(8,4)]
    print('positive events',up,'negative events',down,'sum',up-down,F(up-down,DEN))
    print('same-anchor cancellations',sum(cancelled),'charge histogram {-1,0,+1}',down-sum(cancelled),DEN-up-down+2*sum(cancelled),up-sum(cancelled))
    n5=fifth[(3,)]+fifth[(12,)]-fifth[(1,2)]-fifth[(8,4)]
    print('N=5 numerator for E[X] over 2^40:',n5,'difference on scale 2^48:',n5*256-(up-down))
    return up-down,n5
if __name__=='__main__':
    for l in ['S','G']:
        a=score(l,1);b=score(l,-1)
        print(l,'gap on scale 2^48 for N>=6',b[0]-a[0],'for N=5',256*(b[1]-a[1]))
