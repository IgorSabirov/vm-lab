"""Independent complex-number implementation for small-ring witnesses. Dyadic amplitudes."""
from collections import defaultdict
from itertools import product
from fractions import Fraction
import json
def half(n,i):
    if n[0]=='P':return n[1+i]
    return ('LR'[i],n)
def pair(u,v):
    if u[0]=='L' and v==('R',u[1]):return u[1]
    return ('P',u,v)
def canonical(a):
    return min(a[i:]+a[:i] for i in range(len(a)))
split={3:(1,2),12:(8,4)}
def is_active(a):
    return any(t in split or (t,b[1]) in split.values() for (_,t),b in zip(a,a[1:]+a[:1]))
def geom(a):
    start=next(i for i in range(len(a)) if (a[i-1][1],a[i][1]) not in split.values())
    a=a[start:]+a[:start];out=[];i=0
    while i<len(a):
        n,m=a[i]
        if m in split:
            out.extend((half(n,k),v)for k,v in enumerate(split[m]))
        elif i+1<len(a)and (m,a[i+1][1])in split.values():
            i+=1
            out.append((pair(n,a[i][0]),m+a[i][1]))
        else:out.append((n,m))
        i+=1
    return tuple(out)
def shift(a,d):
    return tuple((pair(half(x,1),half(y,0)),(m&10)|(n&5) if d==1 else (m&5)|(n&10))for (x,m),(y,n)in zip(a,a[1:]+a[:1]))
# Port colour alphabet 0,1,2,3 encoded by 0,1,4,5. Rows expressed as outgoing basis and coefficient.
codes=(0,1,4,5)
def leg(col,hit,law,d):
    if not hit:
        return [((0,2,1,3)[col],1)]
    swap=(0,2,1,3);cyc=(0,2,3,1)
    p=1j if law=='VQ' else -1j
    out=defaultdict(complex)
    for i in (1,2,3):
        for j,entry in ((swap[i],(1+p)/2),(cyc[i],(1-p)/2)):
            x=entry*(1 if i==1 else -1)
            if d==1 and i==col:out[j]+=x
            if d==-1 and j==col:out[i]+=x.conjugate()
    return list(out.items())
def scatter(m,law,d):
    a=codes.index(m&5);b=codes.index((m&10)//2);h=a*b!=0
    return [(codes[x]+2*codes[y],u*v) for (x,u),(y,v)in product(leg(a,h,law,d),leg(b,h,law,d))]
def evolve(z,law,d):
    out=defaultdict(complex)
    for w,c in z.items():
        if d==1:w=shift(geom(w),d)
        for opts in product(*(scatter(m,law,d)for n,m in w)):
            r=tuple((n,x) for (n,_),(x,v) in zip(w,opts))
            if d==-1:r=geom(shift(r,d))
            a=c
            for _,v in opts:a*=v
            out[canonical(r)]+=a
    return {x:y for x,y in out.items() if y}
def run(w,d,sequence,ph=None):
    a=tuple((('N',i),int(x))for i,x in enumerate(w))
    if ph is None:y={a:1}
    else:y={((a[0][0],int(w[0])*c),)+a[1:]:v for c,v in [(4,1),(5,ph)]}
    initial=y
    n=1 if ph is None else 2
    def weight(a):return (a.real*a.real+a.imag*a.imag)
    ops=sequence+([sequence[-1]]if d<0 else [])
    for op in ops:
        y=evolve(y,op,d)
        assert sum(map(weight,y.values()))==n
    p=Fraction(sum(weight(v) for a,v in y.items()if is_active(a)))/n
    for op in reversed(ops):y=evolve(y,op,-d)
    assert y==initial
    return str(p)
if __name__=='__main__':
    data={}
    for w,d,n in [('2111',1,3),('2211',-1,6)]:
        data[w]={}
        for l,p in product(['Q','VQ'],[1,1j,-1j]):
            data[w][l+' '+str(p)]=run(w,d,[l]*n,p)
    data['echo']={a+'->'+b:run('1212',1,[a,a,b,b])for a,b in product(('Q','VQ'),repeat=2)}
    assert list(data['2111'].values())==['1/4','1/2','0','1/4','0','1/2']
    assert list(data['2211'].values())==['5/16','0','5/8','5/16','5/8','0']
    assert list(data['echo'].values())==['133/256','213/256','213/256','133/256']
    with open('../results/witness.json','w')as f:json.dump(data,f,indent=2)
    print(data)
