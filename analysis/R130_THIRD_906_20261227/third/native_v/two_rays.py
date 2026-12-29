"""Same input in both directions. Reflection, time reversal and translation.
No operations on either trajectory after launch. Python 3.10+.
"""
import sys,csv
from pathlib import Path
if not __debug__:raise RuntimeError("run without -O")
def pulse(n,x,y,i,j):
    w=[((x+k*i)%n,(y+k*j)%n)for k in range(3)]
    return set(w[:2]),set(w[1:])
def combine(*a):return tuple(set.union(*layer) for layer in zip(*a))
def go(w,n,dir):
    p,x=w[::dir]
    def val(i,j):return (i%n,j%n)in x
    def action(i,j):
        return (not any(val(i+a,j+b)for a in(-1,1)for b in(-1,1))
        and 1<=sum(val(i+a,j+b)for a,b in((0,1),(0,-1),(1,0),(-1,0)))<=2)
    near={((i+a)%n,(j+b)%n) for i,j in x for a,b in ((0,1),(0,-1),(1,0),(-1,0))}
    return (x,p^{(i,j) for i,j in near if action(i,j)})[::dir]
def Jd(w,n,d):
    return tuple({((d-y)%n,(d-x)%n)for x,y in layer}for layer in w[::-1])
def text(w):
    return ' '.join(f'{x},{y}={int((x,y)in w[0])+2*int((x,y)in w[1])}'for x,y in sorted(set.union(*w)))
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
cases=[['L','d','delay','past_3','future_3','past_out','future_out','past_K','future_K','matched_full_slices']]
trace=[['d','t','x_y_code']]
for n in range(16,129,2):
    m=n//2;h=n-11
    for d in (-1,0):
        def inputs(time):return combine(pulse(n,-6+time,0,1,0),pulse(n,d,-7+d+time,0,1))
        s=inputs(0)
        past=future=s
        for i in range(h):
            assert past==inputs(-i)
            if n==16:trace.append([d,-i,text(past)])
            past=go(past,n,-1)
        assert past==inputs(-h)==Jd(s,n,d)
        for i in range(m+10):
            assert past==Jd(future,n,d)
            assert Jd(past,n,d)==future
            if n==16:
                trace.append([d,-i-h,text(past)])
                if i:trace.append([d,i,text(future)])
            if i==8:assert len(set.union(*past))==len(set.union(*future))==9
            if i==m+9:break
            past=go(past,n,-1);future=go(future,n,1)
        verified=[(m+3,0,1,0),(m+d,-4-d,0,-1)]
        if d==-1:verified.append((m-1,-1,0,1))
        assert future==combine(*(pulse(n,*q) for q in verified))
        assert past==combine(*(pulse(n,d-y-2*j,d-x-2*i,j,i) for x,y,i,j in verified))
        k=len(verified)
        cases.append([n,d,h,-h-8,8,-h-m-9,m+9,k,k,m+10])
for title,data in [('rays',cases),('both16',trace)]:
    with open(out/(title+'.csv'),'w',newline='') as f:csv.writer(f,lineterminator='\n').writerows(data)
print('Two rays of each input:',len(cases)-1,'PASS')
