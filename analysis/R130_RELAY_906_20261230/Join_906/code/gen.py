"""Exhaust 3! x 3! x 9! maps preserving occupancy of each port.
The object perm enumerated here is the INVERSE local contact rule on occupied pairs.
Rows/columns of its input are colours on the observed cut. Both E-channels coincide
with this input if E replaces T_in (+) or T_out (-), as detailed in REPORT.md.
Enumeration does not assume separation of the two ports, symmetry or bit copying."""
import sys,itertools,csv
from pathlib import Path
from collections import Counter
def inv(p):return tuple(p.index(i)for i in range(len(p)))
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
solo=list(itertools.permutations(range(1,4)))
pairs=list(itertools.product(range(1,4),repeat=2))
def inverse(x):return inv((0,*x))[1:]
def name(x):return ''.join(map(str,x))
def asmask(a,b):return a%2+4*(a//2)+2*(b%2)+8*(b//2)
def string(a,b,v,w):
    x=[0]*16
    for i,j in itertools.product(range(4),repeat=2):
        g,h=(v,w) if i*j else (a,b)
        x[asmask(i,j)]=asmask(g[i-1] if i else 0,h[j-1] if j else 0)
    return ''.join(format(x,'X')for x in x)
def check():
    tall=Counter(); kept=[]
    for perm in itertools.permutations(pairs):
        # all combinations with the exception of (2,2) have E=1
        # for each observed port value and E, the isolated decoder cannot vary
        # with the partner's colour. First row and column fix all responses.
        tall['tested']+=36
        a1,a2,a3=perm[0][0],perm[3][0],perm[6][0]
        b1,b2,b3=perm[0][1],perm[1][1],perm[2][1]
        if not (perm[1][0]==perm[2][0]==a1 and perm[5][0]==a2 and perm[7][0]==perm[8][0]==a3 and
                perm[3][1]==perm[6][1]==b1 and perm[7][1]==b2 and perm[5][1]==perm[8][1]==b3):continue
        tall['contact_preimages']+=1
        ai=(a1,a2,a3);bi=(b1,b2,b3)
        assert ai in solo and bi in solo
        assert perm[4]==(a2,b2)
        v,w=inverse(ai),inverse(bi)
        for r,s in itertools.product(solo,repeat=2):
            # E=0 at observed (2,2), E=1 at incident singletons of colour 2.
            if perm[4]!=(r[1],s[1]):continue
            assert (r[1],s[1])==(ai[1],bi[1])
            a,b=inverse(r),inverse(s)
            tall["local"]+=1
            kept.append([*map(name,(a,b,v,w)),string(a,b,v,w)])
    return tall,kept
def pair(p,q,k,g):
    theta=k
    for _ in range(g-1):theta=int(p[theta-1])
    return int(q[theta-1])!=k
def transfer(p,q,j):
    # Includes fixed 0. Each bit tested in both contexts over all four colours.
    return all(((int(z)>>1-j)&1)==((c>>j)&1) for f in (p,q) for c,z in enumerate('0'+f))
if not __debug__:raise RuntimeError('enable assertions')
tall,kept=check()
assert len(kept)==144 and tall['tested']==13063680
print(tall)
with open(out/'candidates.csv','w') as h:
    w=csv.writer(h,lineterminator='\n')
    w.writerow('soloA soloB contactA contactB code high_to_low any_layer E1 E2 E3 E23 E123 any_E'.split())
    for a,b,c,d,code in sorted(kept):
        ports=[(a,c),(b,d)]
        hi=all(transfer(p,q,1) for p,q in ports)
        flex=all(any(transfer(p,q,j) for j in (0,1))for p,q in ports)
        e=[all(pair(p,q,1,g) for p,q in ports) for g in (1,2,3)]
        anyE=all(any(all(pair(p,q,k,g) for g in (1,2,3))for k in (1,2,3))for p,q in ports)
        w.writerow((a,b,c,d,code,*map(int,(hi,flex,*e,all(e[1:]),all(e),anyE))))
