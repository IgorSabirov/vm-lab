"""Reversible lower row from Parts 906. The sole transport is in Engine."""
def read(s):return tuple(int(v,16) for v in s)
def out(w):return ''.join(format(v,'X') for v in w)
def mir(x):return ((x&5)<<1)|((x&10)>>1)
dr={}
for z in (0,1):
    c=(2+8*z,1+4*z,9+4*z,6+8*z)
    dr.update(zip(c,c[1:]+c[:1]))
dl={mir(k):mir(v) for k,v in dr.items()}
def inv(d):return {v:k for k,v in d.items()}
tables={1:((dr,-1),(dl,1)),-1:((inv(dl),1),(inv(dr),-1))}
def D(w,s):
    for d,o in tables[s]:
        w=tuple(d.get(x,x) if (w[(i+o)%len(w)]&3)==3 else x for i,x in enumerate(w))
    return w
def charge(w):
    m=sum((x&3).bit_count() for x in w)
    r=sum((x>>2).bit_count() for x in w)
    c=sum(int((x&3)==3)*(bool(w[i-1]&1)+bool(w[(i+1)%len(w)]&2)) for i,x in enumerate(w))
    return m,c,r
