"""Test a finite power identity on all 2**(4*k+1) possible binary light cones."""
def anf(f):
    v=list(f)
    for i in (1,2,4,8,16):
        for j in range(32):
            if j&i:v[j]^=v[j^i]
    return [i for i,a in enumerate(v) if a]
def apply(terms,s,mask):
    result=0
    bits=s[::-1]
    for t in terms:
        m=mask
        while t:
            m=m&bits[(t&-t).bit_length()-1]
            t&=t-1
        result^=m
    return result
def bitplane(n,i):
    length=1<<i
    v=((1<<length)-1)<<length
    for k in range(i+1,n):
        v|=v<<(1<<k)
    return v
def power(f,k,drift):
    n=4*k+1
    mask=(1<<(1<<n))-1
    plane=[bitplane(n,i) for i in range(n)]
    target=plane[k*(2-drift)]
    v=plane
    terms=anf(f)
    for j in range(k):
        v=[apply(terms,v[i:i+5],mask)for i in range(len(v)-4)]
    return (v[0]^target).bit_count()
