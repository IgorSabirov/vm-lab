from common import *
def graph(g,key):
    adj=C.defaultdict(set)
    for y,xs in g.items():
        for a,b in pairs(xs):
            i=key[a];j=key[b]
            if i==j:return None
            adj[i].add(j);adj[j].add(i)
    return adj
def colouring(adj,k):
    import heapq
    h=[(len(v),x) for x,v in adj.items()];heapq.heapify(h)
    rem={x:len(v) for x,v in adj.items()};order=[]
    while h:
        deg,v=heapq.heappop(h)
        if deg>=k:break
        if v not in rem:continue
        assert deg==rem.pop(v)
        order.append(v)
        for t in adj[v]:
            if t in rem:
                rem[t]-=1
                heapq.heappush(h,(rem[t],t))
    col={}
    def avail(x):
        return {col[t] for t in adj[x] if t in col}
    def solve(rows):
        if not rows:return True
        x=max(rows,key=lambda y:(len(avail(y)),rem[y],y))
        banned=avail(x)
        for c in range(min(k,len(set(col.values()))+1)):
            if c in banned:continue
            col[x]=c
            if solve(rows-{x}):return True
            del col[x]
        return False
    if not solve(set(rem)):return None
    for v in reversed(order):
        banned=avail(v);col[v]=next(i for i in range(k) if i not in banned)
    assert all(col[v]!=col[t] for v in adj for t in adj[v])
    return col
def bits(x,lags):
    return ''.join(str(int(d[x][u-1]!=8)) for u in lags)
def vals(x,lags):
    return enc([d[x][u-1] for u in lags])
def linear(adj):
    n=len(next(iter(adj)));diff={int(a,2)^int(b,2) for a in adj for b in adj[a]}
    cov=[sum(1<<j for j,z in enumerate(sorted(diff)) if (z&w).bit_count()%2) for w in range(1<<n)]
    full=(1<<len(diff))-1
    for a,b in pairs(range(1,1<<n)):
        if cov[a]|cov[b]==full:return [a,b]
logs=[];tables=[];routes=[]
for b,h in [(3,0),(3,1),(10,0),(10,1)]:
    group=fibres(b,h)
    g={y:xs for y,xs in group.items() if len(xs)>1}; maxn=max(map(len,g.values()))
    q=sorted({x for xs in g.values() for x in xs})
    scenarios=[('B6',bits,[6,12,27,29,60,72]),('B10',bits,list(range(2,21,2))),('D5',vals,[27,29,59,60,72])]
    scenarios+=[('D'+str(k)+'recent',vals,list(range(1,k+1))) for k in ([*range(10,38),72] if (b,h)==(3,0) else [11,20,72])]
    for name,f,lags in scenarios:
        key={x:f(x,lags) for x in q}
        adj=graph(g,key)
        if adj is None:
            logs.append([b,h,name,maxn,'','','','not injective']);continue
        if name[0]=='B':l=linear(adj)
        else:l=None
        for k in range(maxn,12):
            cols=colouring(adj,k)
            if cols is not None:break
        assert cols is not None
        logs.append([b,h,name,maxn,len(adj),sum(map(len,adj.values()))//2,k,str(l)])
        print(logs[-1],flush=True)
        if name=='B6' or name=='B10' or name in ('D20recent','D72recent') or b==3 and h==0:
            tables.extend([b,h,name,a,c] for a,c in sorted(cols.items()))
        for y,xs in g.items():
            assert len({cols[key[x]] for x in xs})==len(xs)
        if name=='B6' and b==10 and h==1:
            for y,xs in sorted(g.items()):
                for x in sorted(xs):
                    routes.append([encode(y),cols[key[x]],encode(x),key[x],int(y==x)])
write('colouring_summary.csv','budget add_clean signal max_fibre vertices edges min_colours linear2',logs)
write('codebook.csv','budget add_clean signal key symbol',tables)
write('routing.csv','Y symbol X bits6 untouched',routes)
