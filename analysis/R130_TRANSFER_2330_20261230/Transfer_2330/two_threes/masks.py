"""Independent dense checks of the exact recurrences modulo cyclic rotation."""
import csv
import sys
if not __debug__:
    raise RuntimeError("run with assertions")

def I(w):
    # A seam can always be chosen between two blocks of the substitution.
    if w[-1]+w[0] in ('84','12'):
        w=w[-1]+w[:-1]
    i=0
    out=[]
    while i<len(w):
        if w[i:i+2] in ('84','12'):
            out.append('C' if w[i]=='8' else '3')
            i+=2
        else:
            out.append({'C':'84','3':'12'}.get(w[i],w[i]))
            i+=1
    return ''.join(out)

def Q(w,s):
    return ''.join('%X'%((int(v,16)&10)|(int(w[(i+s)%len(w)],16)&5)) for i,v in enumerate(w))

def colour(mask,s):
    a=(mask&1)+((mask>>1)&2)
    b=((mask>>1)&1)+((mask>>2)&2)
    c=((0,2,3,1) if s==1 else (0,3,1,2)) if a*b else (0,2,1,3)
    return '0145'[c[a]],'028A'[c[b]]
def Ltable(s):
    def f(i):
        a,b=colour(i,s)
        return '%X'%(int(a,16)|int(b,16))
    return str.maketrans('0123456789ABCDEF',''.join(f(i) for i in range(16)))
F=Ltable(1)
R=Ltable(-1)
def plus(x):
    return Q(I(x),1).translate(F)
def pre(x):
    return Q(x.translate(R),-1)
def minus(x):
    return I(pre(x))
def run(x,f,n):
    for _ in range(n): x=f(x)
    return x
def verify(u,v):
    assert len(u)==len(v) and v in u+u,(u,v)
def pair(a,b,c='3'):
    return c+'0'*(a-1)+c+'0'*(b-1)

def checks():
    for a in range(1,16,2):
        for b in range(1,16,2):
            x=pair(a,b)
            for u in (x,x[1:]+x[0]):
                y=run(u,plus,a+b+3)
                verify(y,pair(a+2,b+2))
                verify(run(y,minus,a+b+3),u)
            yield ['forward_return_both_cuts',a,b,a+b+3,len(y)]
    for d in range(1,11):
        x=pair(1,2*d+1)
        t=0
        for r in range(8):
            T=16*d*r+8*r*(r+1)+1 if r else 2*d+1
            x=run(x,minus,T-t)
            t=T
            verify(pre(x),pair(2*d,2*r+1,'C'))
            yield ['inverse_pre_I_C',d,r,T,len(x)]
    x='33'
    t=0
    for j in range(10):
        T=2+4*j*j+6*j
        x=run(x,minus,T-t)
        t=T
        verify(pre(x),pair(2+4*j,2+4*j))
        yield ['inverse_pre_I_3',0,j,T,len(x)]
    for a,b,t in [(1,3,72),(7,9,105)]:
        x=pair(a,b)
        verify(run('906',plus,t),x)
        verify(run(x,minus,t),'906')
        yield ['906_time_shift',a,b,t,len(x)]
if __name__=='__main__':
    writer=csv.writer(sys.stdout,lineterminator='\n')
    writer.writerow(['check','d_or_a','r_or_b','elapsed','length'])
    writer.writerows(checks())
