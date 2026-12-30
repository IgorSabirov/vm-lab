"""Fixed occupancy. Restore bits from bare E in both orientations. No post-initial colour inputs."""
from layers import *
from random import Random
def bare(w,s,h):
    u=dense.parse(w)
    for t in range(h):
        y,u=dense.step(u,s)
        yield {(i,j)for i,j,*_ in marks(y,s)}
def plus(x):
    m=len(x)
    e=list(bare(word(x),1,28))
    W={(i)for i in range(m)if (5*i+3,(i-2)%m)not in e[16]}
    r=[]
    for i in range(m):
        a=(5*i+2,(i-3)%m)
        if i in W:r.append('W')
        elif (i-1)%m in W:
            assert (a in e[26])+(a in e[27])==1
            r.append('U' if a in e[26]else 'V')
        else:r.append('?')
    assert all(c=='?'or c==x[i]for i,c in enumerate(r))
    return ''.join(r)
def minus(x):
    m=len(x)
    for p,q,t,d in [('B45140','B45410',1,4),('754104','751404',2,3)]:
        e=list(bare(''.join(p if u=='X'else q for u in x),-1,t+1))
        assert e[t]=={(5*i+d,(i+1)%m) for i in range(m) if x[i]=='X'}
        r=''.join('X'if (5*i+d,(i+1)%m)in e[t]else 'Y' for i in range(m))
        assert r==x
    return r
if __name__=='__main__':
    rng=Random(906)
    with (Path(sys.argv[1])/'orders.csv').open('w')as o:
        z=csv.writer(o,lineterminator='\n');z.writerow('k variant starts max_m'.split())
        for k in [*range(1,10),16,32,64,128]:
            tests=list(product('01',repeat=k))if k<=9 else [tuple(rng.choice('01') for _ in range(k))for _ in range(8)]
            for b in tests:
                u=''.join('WU'if c=='0'else 'WV' for c in b)
                v=''.join('X' if c=='0'else 'Y'for c in b)
                assert plus(u)==u and minus(v)==v
            z.writerow([k,'all' if k<=9 else 'sample',len(tests),2*k])
    print('Two local rules verified')
