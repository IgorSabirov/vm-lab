from atlas import *
def timeline(z,h):
    d={0:z}
    for s in [1,-1]:
        u=z
        for i in range(h):_,u=dense.step(u,s);d[(i+1)*s]=u
    return d
def at(z):
    y,u=dense.step(z,1)
    return (len(u)-len(y),int(any(m&6==6 and a==2 for m,a,b in y)),int(any(i==0 and j==2 for i,j,*_ in marks(y,1))))
if __name__=='__main__':
 for axes in (1,3):
    W=growing();D=defaultdict(list)
    for w,b in product(W,range(axes)):
        z=timeline(labels(w,0,b),10)
        t=min(k for k,v in z.items()if len(v)==3)
        D[canonical(z[t])].append((w,b,t))
    print(axes,len(D),list(D.values())[:5])
    tab=[timeline(z,100)for z in D]
    for mask in ('D','Y','E','DY','DE','YE','DYE'):
        def part(h):
            v=defaultdict(list)
            for j,row in enumerate(tab):
                key=tuple(tuple(m for m,k in zip(at(row[t]),'DYE') if k in mask)for t in range(-h,h))
                v[key].append(j)
            return v
        t=part(100)
        print(mask,len(t),Counter(len(v)for v in t.values()),next(h for h in range(1,101)if len(part(h))==len(t)))
