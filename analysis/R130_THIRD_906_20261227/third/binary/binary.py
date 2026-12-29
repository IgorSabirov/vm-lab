from itertools import product
def rules(r):
    n=2**(2*r)
    def dfs(a):
        if len(a)==n:
            yield tuple(((j>>r)&1)+a[j>>1]-a[j%n] for j in range(2*n))
            return
        k=len(a)
        prev=k//2; b=(k>>r)&1
        for v in (a[prev]+b, a[prev]+b-1):
            good=True
            for j in ((k+n),2*k,2*k+1):
                u,w=j>>1,j%n
                if u<=k and w<=k:
                    f=((j>>r)&1)+(v if u==k else a[u])-(v if w==k else a[w])
                    if f not in (0,1):
                        good=False;break
            if good: yield from dfs(a+[v])
    yield from dfs([0])
def run(w,f,r):
    return tuple(f[sum(w[(i+j-r)%len(w)]<<(2*r-j) for j in range(2*r+1))] for i in range(len(w)))
def inj(f,r):
    n=1<<(2*r)
    g=[[] for i in range(n*n)]
    for x in range(2*n):
        for y in range(2*n):
            if f[x]==f[y]:g[(x>>1)*n+(y>>1)].append(x%n*n+y%n)
    for i in range(n*n):
        if i//n==i%n:continue
        seen=set();q=[i]
        while q:
            u=q.pop()
            for v in g[u]:
                if v==i:return False
                if v not in seen: q.append(v);seen.add(v)
    return True
if __name__=='__main__':
 for r in (1,2):
    allr=list(rules(r))
    fs=[f for f in allr if inj(f,r)]
    print(r,len(allr),len(fs))
    for f in fs:
        v=run((0,0,0,0,1,0,0,0,0),f,r).index(1)-4
        print(hex(sum(t<<i for i,t in enumerate(f))),v)
