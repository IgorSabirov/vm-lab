"""Small independent check of both residuals after allowing false merges.
Node notation is a high upper and a low lower nibble, as in minus_gf.cc.
All sums here are signed counts on a common denominator 256**6.
"""
from itertools import product
from verify import inverse
ML=(0x10,0x80)
MR=(0x20,0x40)
splits=(0x30,0xC0)
bad=((0x10,0x40),(0x80,0x20))
valid=((0x10,0x20),(0x80,0x40))
four=valid+bad

# The only gate acting on L1 here is the inverse DR controlled by L0.
def dr_inverse(x):
    ring=[(2,1,9,6),(10,5,13,14)]
    for c in ring:
        if x in c:return c[c.index(x)-1]
    return x
def left_cases(law):
    # For 82 at n3,n4, B(n3) changes from A to 2. Thus only second
    # merge 12 can be gained. It forces n2=0 and A(n1)=1.
    counts=0
    for i,j in product(range(256),repeat=2):
        if i in splits or j in splits or (i,j) in four: continue
        w=dr_inverse(j&15) if (i&3)==3 else j&15
        if w&5: continue
        if (inverse(j>>4,law)&5)==1:counts+=1
    return counts

def merge_bit(a,b,c,law):
    x,y,z=[inverse(t,law) for t in (a,b,c)]
    p=(x&5)|(y&10)
    r=(y&5)|(z&10)
    return int((p,r) in ((1,2),(8,4)))
def last_cases(law):
    # The only influence of the discarded successor on the mean comes
    # from a possible third merge. D acts by permutations on nonzero L5.
    rows=[]
    for p,q,r in product(four,repeat=3):
        a,b,c=((x|y)>>4 for x,y in (p,q,r))
        diff=merge_bit(a,b,r[0]>>4,law)-merge_bit(a,b,c,law)
        if diff:rows.append((''.join('%X'%(x>>4) for x in p+q+r),diff))
    return rows
if __name__=='__main__':
    for law in ('S','G'):
        print(law,'prefixes 82',left_cases(law),'extra terms on truncation',last_cases(law))
        assert left_cases(law)==254*15-2
        assert last_cases(law)==([('821212',1)] if law=='S' else [])
