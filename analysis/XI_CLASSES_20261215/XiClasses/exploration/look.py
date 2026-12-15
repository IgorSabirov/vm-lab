from original import *
def compute(n,Z,changes):
 q=3;g=[];e=[]
 for i in range(n):
    z=1 if q==0 else 2
    if i in Z:
        s=changes.get(i,'F')
        a,b={'O':(z,z),'F':(z,3-z),'K':(3-z,3-z),'W':(3-z,z)}[s]
        g.append(a);e.append(b);q=3-q
    else:g.append(q);e.append(q)
 x=tuple(g),tuple(e);b=frozenset();seen=set();trace=[]
 while (x,b) not in seen:
    hit=local(x)-b
    if hit:trace.append((len(seen),sorted(hit)))
    seen.add((x,b));b=b|hit;x=send(x,b)
 return sorted(Z-b),sorted(b-Z),trace
if __name__=='__main__':
 for d in range(1,10):
    print('d',d)
    for s in ('O','OO','OW','WO','OOW','OFO','OOO','OWO','OOOO','OWWW'):
        n=4*d; Z=set(range(0,n,d))
        miss,extra,trace=compute(n,Z,{i*d:a for i,a in enumerate(s)})
        print(s,miss,extra,trace)
