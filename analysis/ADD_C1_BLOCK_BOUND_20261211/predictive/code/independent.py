"""Check short witnesses without the calendar, and test the cyclic algebra separately."""
from rings import evts
from rate import M,src,out,write,tail,readings,csv,gcd
import numpy as np
def audit():
    short=[]
    for p,q in [(2,2),(3,3),(2,4),(4,6),(6,9),(4,4)]:
        P=p*q;m=M(p,q)
        seen={}
        for row in csv.DictReader((src/'classes.csv').open()):
            if (p,q)!=(int(row['p']),int(row['q'])):continue
            L=int(row['L']);w=row['word'];n=(2*(L+P)+3)*P
            e=tail(readings(w),n)
            for i in range(P):
                key=L,i,tuple(e[i:i+m-1])
                end=e[i+m-1]
                if key in seen and seen[key][1]!=end:
                    v,t=seen[key]
                    N=n+i
                    def check(w):
                        return evts(w,N+m+P)[N:N+m+P]
                    x,y=check(v),check(w)
                    assert x[:m-1]==y[:m-1]==list(key[-1]) and (x[m-1],y[m-1])==(t,end)
                    short.append([p,q,L,v,w,N,m-1,' '.join(map(str,x[:m-1])),t,end]);break
                seen[key]=w,end
            else:continue
            break
    write('short.csv','p q L first second n shared history next1 next2',short)
def masks():
    rows=[]
    for a in range(2,51):
        for b in range(2,51):
            if gcd(a,b)!=1:continue
            u0=pow(b,-1,a);v0=(a*b+1-b*u0)//a
            h=(a-1)*(b-1)+1
            d={(b*u+a*v)%(a*b):(u,v) for u in range(a) for v in range(b)}
            assert len(d)==a*b
            assert d[0]==(0,0) and d[h-1]==(u0-1,v0-1)
            V=set(range(a+b));edges=[(u,a+v) for k,(u,v) in d.items() if k>=h]
            C=[]
            while V:
                c={min(V)}
                while True:
                    prev=len(c)
                    for u,v in edges:
                        if u in c or v in c:c.update([u,v])
                    if len(c)==prev:break
                C.append(c);V-=c
            assert len(C)==2 and C[0]==set(range(u0))|set(range(a+v0,a+b))
            for u in range(a):
                for v in range(b):
                    t=b*u+a*v
                    if u<u0 and v<v0:assert t<h
                    if u>=u0 and v>=v0:assert a*b<t<a*b+h
            rows.append([a,b,h,u0,v0,len(edges)])
    write('cuts.csv','a b h u0 v0 edges',rows)
if __name__=='__main__':audit();masks()
