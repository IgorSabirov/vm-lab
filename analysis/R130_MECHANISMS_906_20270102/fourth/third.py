"""Exact third-length increment per INITIAL site for untagged G and S.
Lower nibble encodes the upper physical row. The high nibble encodes the lower row.
Enumeration uses positive and negative integer weights, with no simulation cutoff.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache

N=14
BASE=256
DEN=BASE**N
PAIR={(1,2):3,(8,4):12}
SPLIT={c:p for p,c in PAIR.items()}
LEFT={r:l for l,r in PAIR}
RIGHT=dict(PAIR.keys())
TOKENS=[((r,),SPLIT.get(r,(r,))) for r in range(256)]+[(r,(v,)) for r,v in PAIR.items()]

def color(x,law,s):
    a,b=x&5,x&10
    def rotate(v,j):
        if v==0:return 0
        if a and b and law=='G':
            cycle=[j,j*4,j*5]
            return cycle[(cycle.index(v)+s)%3]
        return {j:j*4,4*j:j,5*j:5*j}[v]
    return (x&240)|rotate(a,1)|rotate(b,2)

def collide(w,delta):
    for cycle in ((2,1,9,6),(10,5,13,14)):
        if w in cycle:return cycle[(cycle.index(w)+delta)%4]
    return w

def terms(law,s):
    # Enumerate exactly those raw cylinders before the penultimate I that
    # produce a prescribed branch of the final I, including edge exclusions.
    fixed=0xAA if s==1 else 0x55
    moving=255^fixed
    def project(x):
        return x if s==1 else color(x,law,-1)
    result={}
    for branch in [(3,),(12,),(1,2),(8,4)]:
        raw=[color(x,law,-1) if s==1 else x for x in branch]
        masks=[fixed]+[255]*(len(raw)-1)+[moving]
        vals=[raw[0]&fixed]+([(raw[0]&moving)|(raw[1]&fixed)] if len(raw)==2 else [])+[raw[-1]&moving]
        counts=Counter()
        def visit(j,w):
            if j>=len(vals):
                for left in ([(),(LEFT[w[0]],)] if w[0] in LEFT else [()]):
                    for right in ([(),(RIGHT[w[-1]],)] if w[-1] in RIGHT else [()]):
                        word=left+w+right
                        assert len(word)<=6
                        counts[word]+=(-1)**(len(left)+len(right))
                return
            for key,emitted in TOKENS:
                if w and (w[-1],key[0]) in PAIR:continue
                for off in range(1 if w else len(emitted)):
                    em=emitted[off:]
                    if all((project(x)&m)==v for x,m,v in zip(em,masks[j:],vals[j:])):
                        visit(j+len(em),w+key)
        visit(0,())
        result[branch]={w:z for w,z in counts.items() if z}
    return result

def raw_density(x):
    # Multiplicity of the output word x after I on the original iid ring,
    # per original site, in units of 1/DEN. An exterior match is possible
    # on either/both sides, and the two boundary factors multiply.
    k=len(x)
    cost=k+sum(v in SPLIT for v in x)-sum(p in PAIR for p in zip(x,x[1:]))
    edge=(x[0] in LEFT)+(x[-1] in RIGHT)
    assert cost+edge<=N
    return (511**edge)<<(8*(N-cost-edge))

def density_builder(law,s):
    fixed=0xAA if s==1 else 0x55
    moving=255^fixed
    ext_left=[i for i in range(256) if not i&fixed]
    ext_right=[i for i in range(256) if not i&moving]
    pre=[color(i,law,-1) if s==1 else i for i in range(256)]
    post=[color(i,law,+1) if s<0 else i for i in range(256)]
    @lru_cache(None)
    def density(y):
        # Pull back D using its two exterior gate flags, then invert LQ or Q^- L^-.
        inside=[int((v&48)==48) for v in y]
        total=0
        for gl in range(2):
            for gr in range(2):
                gates=[gl]+inside+[gr]
                r=[pre[(v&15)|(collide(v>>4,-s*(gates[j]-gates[j+2]))<<4)] for j,v in enumerate(y)]
                body=tuple(post[(v&moving)|(w&fixed)] for v,w in zip(r,r[1:]))
                for l in ext_left:
                    a=post[(r[0]&fixed)|l]
                    p=1 if l&48 else 2*(1-gl)
                    if not p:continue
                    for e in ext_right:
                        b=post[(r[-1]&moving)|e]
                        q=1 if e&48 else 2*(1-gr)
                        if not q:continue
                        total+=p*q*raw_density((a,)+body+(b,))
        assert total%4==0
        return total//4
    return density

def expectation(law,s):
    density=density_builder(law,s)
    expr=terms(law,s)
    ans2=0;ans3=0
    for branch,cs in expr.items():
        p2=sum(c*(DEN//256**len(y)) for y,c in cs.items())
        p3=sum(c*density(y) for y,c in cs.items())
        print(law,s,branch,'cylinders',len(cs),'lengths',sorted(Counter(map(len,cs)).items()),'d2',Fraction(p2,DEN),'d3',Fraction(p3,DEN),flush=True)
        sign=1 if len(branch)==1 else -1
        ans2+=sign*p2
        ans3+=sign*p3
    return Fraction(ans2,DEN),Fraction(ans3,DEN)
if __name__=='__main__':
    for law in ('G','S'):
        p,m=expectation(law,1),expectation(law,-1)
        for j in (0,1):
            print(law,j+2,'plus',p[j],float(p[j]),'minus',m[j],float(m[j]),'gap',m[j]-p[j],float(m[j]-p[j]),flush=True)
