"""Independent bit-row evolution; natural and omission histories, full outgoing words."""
import sys,csv
from itertools import product
from pathlib import Path
if not __debug__:raise RuntimeError('no -O')
out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
def move(s):
    a,b=s
    # Coordinates are bit positions along a row, no sparse neighbourhood counter.
    left=lambda r: ((r<<1)&mask)|(r>>(L-1))
    right=lambda r: (r>>1)|((r&1)<<(L-1))
    y=[]
    for i,r in enumerate(b):
        u,d=b[i-1],b[(i+1)%L]
        l,h=left(r),right(r)
        side=u|l|h|d
        many=(u&d&(l|h))|(l&h&(u|d))
        f=side &~many &~(left(u|d)|right(u|d))
        y.append(a[i]^f)
    return b,tuple(y)
def flip(s):return s[::-1]
def inv(s):return flip(move(flip(s)))
def prep(*pulses):
    arr=[[0]*L for _ in range(2)]
    for x,y,i,j in pulses:
        for a in range(2):
            for k in (a,a+1):
                arr[a][(y+k*j)%L]|=1<<((x+k*i)%L)
    return tuple(map(tuple,arr))
def key(s):return tuple(sum(a.bit_count()for a in row) for row in s)
def bit(s,x,y):return (s[1][y%L]>>(x%L))&1
def emit(s):
    return ' '.join(f'{x},{y}={((a>>x)&1)+2*((b>>x)&1)}' for y,(a,b) in enumerate(zip(*s)) if a|b for x in range(L) if (a|b)>>x&1)
def together(parts,flags):return prep(*(sig for sig,f in zip(parts,flags) if f))
def experiment(d):
    start=prep((-6,0,1,0),(d,-7+d,0,1))
    pos=neg=start
    path=[start]
    for t in range(1,m+10):
        p,n=move(pos),inv(neg)
        assert inv(p)==pos and move(n)==neg
        pos,neg=p,n;path.append(pos)
    for t in range(8,m+4):
        assert path[t]==prep((t-6,0,1,0),(6-t,-2,-1,0),(t-6+2*d,-2,1,0))
    if L==16:
        for t,s in enumerate(path):trace.append([d,t,emit(s)])
    for u,v,w in product(range(2),repeat=3):
        flags=(u,v,w)
        s=together(((2,0,1,0),(-2,-2,-1,0),(2+2*d,-2,1,0)),flags)
        for t in range(8,m+10):
            if u*v*w:assert s==path[t]
            if t==m+6-d:
                north,south=bit(s,m+d,-3),bit(s,m+d,-1)
                assert (north,south)==(v*w,(1-u*(1+d))*v*w)
            if t<m+9:s=move(s)
        pulses=[(m+3,0,1,0)] if u else []
        if v*w:
            pulses.append((m+d,-4-d,0,-1))
            if not u*(1+d):pulses.append((m+d,d,0,1))
        else:
            if v:pulses.append((6-(m+9),-2,-1,0))
            if w:pulses.append((m+3+2*d,-2,1,0))
        assert s==prep(*pulses),(L,d,flags,emit(s),emit(prep(*pulses)))
        count=u+v+w-(1+d)*u*v*w
        assert len(pulses)==count and key(s)==(2*count,2*count)
        assert move(s)==prep(*[(x+i,y+j,i,j) for x,y,i,j in pulses])
        rows.append([L,d,u,v,w,m+d,m+6-d,north,south,m+9,count,*key(s)])
    p=path[-1]
    for t in range(m+8,-1,-1):
        p=inv(p)
        assert p==path[t]
rows=[['L','d','u','v','w','x','first_emission','to_negative_y','to_positive_y','t_out','packets','previous_ones','current_ones']]
trace=[['d','t','x_y_code']]
for L in range(16,129,2):
    m=L//2;mask=(1<<L)-1
    for d in (-1,0):experiment(d)
for name,table in [('branches',rows),('out16',trace)]:
    with (out/(name+'.csv')).open('w',newline='') as f:csv.writer(f,lineterminator='\n').writerows(table)
print(len(rows)-1,'directional emissions, full output and next translation PASS')
