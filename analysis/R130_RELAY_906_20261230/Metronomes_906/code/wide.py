"""Exhaust 3! x 3! x 9! maps preserving occupancy of each port.
The object perm enumerated here is the INVERSE local contact rule on occupied pairs.
Rows/columns of its input are colours on the observed cut. Both E-channels coincide
with this input if E replaces T_in (+) or T_out (-), as detailed in REPORT.md.
Enumeration does not assume separation of the two ports, symmetry or bit copying."""
import sys,itertools,csv
from pathlib import Path
from collections import Counter
from port import inv,table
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
            same=a==b and v==w
            different=(a,b)!=(v,w)
            fwd=(v[1],w[1])!=(2,2)
            back=(r[0],s[0])!=(1,1)
            sq=a==r and b==s
            qual=different and fwd and back and sq
            tall['local']+=1;tall['other_than_symmetry']+=int(qual)
            good=True
            for label,active in zip(('same','nontrivial','untrapped_plus','untrapped_both','free_involution'),(same,different,fwd,back,sq)):
                good=good and active;tall[label]+=int(good)
            kept.append([*map(name,(a,b,v,w)),int(same),int(different),int(fwd),int(back),int(sq),int(good),string(a,b,v,w)])
    return tall,kept
if __name__=='__main__':
    assert __debug__
    tall,kept=check()
    assert [tall[x] for x in ('tested','contact_preimages','local','same','nontrivial','untrapped_plus','untrapped_both','free_involution')]==[13063680,36,144,12,6,4,3,1]
    result=[x[-1]for x in kept if x[-2]]
    ref=(Path(__file__).resolve().parents[1]/'inputs/originals/Inv_906_README.md').read_text()
    assert len(result)==1 and 'выход   '+result[0] in ref
    table(out,'wide','solo_A solo_B contact_A contact_B symmetric distinct pass_plus pass_minus involution selected outputs_0_to_F',kept)
    table(out,'filters','condition count',sorted(tall.items()))
    print(tall,result)
