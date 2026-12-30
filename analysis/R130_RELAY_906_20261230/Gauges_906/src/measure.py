from aliases import *
from itertools import product
def words(n):return [''.join(v)for v in product('3679BCDEF',repeat=n)]
def line(w,s,h):
    z=dense.parse(w)
    for j in range(h):
        y,u=dense.step(z,s)
        A={a:m for m,a,b in y if a!=None}
        B={b:m for m,a,b in y if b!=None}
        T={(a,b)for m,a,b in y if a!=None and b!=None}
        E={(a,b)for a,b,*_ in marks(y,s)}
        yield y,u,T,E,A,B
        z=u
def raw(w,s,h):
    n=len(w)
    data=defaultdict(int)
    for t,(y,u,T,E,A,B)in enumerate(line(w,s,h)):
        for (tags,p,i,side,which)in [(A,'A',1,0,1),(B,'B',0,1,0)]:
            for tag,m in tags.items():
                for k in (0,1):
                    bit=m>>(2*k+i)&1
                    stem=p+str(tag)+str(k)
                    data['T'+stem]|=bit<<t
                    # Read a bare existing wire after the full step, no event signal.
                j=next(mask for mask,a,b in u if (a,b)[side]==tag)
                for k in (0,1):
                    data['U'+p+str(tag)+str(k)]|=(j>>(2*k+i)&1)<<t
        for a,b in E:
            for k in (0,1):
                data['EA'+str(a)+str(k)]|=(B[b]>>(2*k+1)&1)<<t
                data['EB'+str(b)+str(k)]|=(A[a]>>(2*k)&1)<<t
        for a in range(n):
            for b in range(n):
                for letter,events in [('E',E),('T',T)]:
                    data[letter+str(a)+str(b)]|=int((a,b)in events)<<t
    return data
def signals(n,H):
    ws=words(n);S={}
    for w in ws:
        for s in (1,-1):S[w,s]=raw(w,s,H)
    return S
def countclasses(w,S,names,ss,h):
    a=defaultdict(list)
    mask=(1<<h)-1
    for x in w:
        a[tuple(S[x,s][i]&mask for i in names for s in ss)].append(x)
    return list(a.values())
if __name__=='__main__':
    n=3;W=words(n);S=signals(n,40)
    for mode in ('T','U','E'):
        for sign,ss in [('+',(1,)),('-' ,(-1,)),('both',(1,-1))]:
            res=[]
            for b,k,r,p,q in product(range(3),range(2),range(2),range(3),range(3)):
                names=(mode+'A0'+str(k),mode+'B'+str(b)+str(r),'E'+str(p)+str(q))
                f=lambda h:len(countclasses(W,S,names,ss,h))
                z=f(40)
                if z==len(W):
                    i,j=0,40
                    while j-i>1:
                        h=(i+j)//2
                        if f(h)==len(W):j=h
                        else:i=h
                else:j=41
                res.append((729-z,j,names))
            print(mode,sign,sorted(res)[:5],flush=True)
