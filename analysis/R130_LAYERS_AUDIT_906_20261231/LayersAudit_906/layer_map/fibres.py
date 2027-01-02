from common import *
def graph(g,key):
    adj=C.defaultdict(set)
    for y,xs in g.items():
        for a,b in pairs(xs):
            i=key[a];j=key[b];assert i!=j
            adj[i].add(j);adj[j].add(i)
    return adj
def greedy(adj):
    import heapq
    h=[(len(v),x) for x,v in adj.items()];heapq.heapify(h)
    rem={x:len(v) for x,v in adj.items()};order=[];w=0
    while h:
        k,v=heapq.heappop(h)
        if v not in rem:continue
        assert k==rem.pop(v)
        w=max(w,k);order.append(v)
        for t in adj[v]:
            if t in rem:
                rem[t]-=1
                heapq.heappush(h,(rem[t],t))
    col={}
    for v in reversed(order):
        banned={col[t] for t in adj[v] if t in col}
        col[v]=next(i for i in range(len(banned)+1) if i not in banned)
    assert all(col[v]!=col[t] for v in adj for t in adj[v])
    return col,w
def age(xs,D):
    return max((depth(D[a],D[b]) for a,b in pairs(xs)),default=0)
stats=[];colstats=[];color=[];edges=[];certs=[]
for B in range(2,11):
 for healthy in [0,1]:
    g=fibres(B,healthy)
    conflicts={y:xs for y,xs in g.items() if len(xs)>1}
    cnt=C.Counter(len(xs) for xs in g.values())
    def dev(f):
        return sum(len({f(x) for x in xs})>1 for xs in conflicts.values())
    signatures=[dev(lambda x:clean[x]),dev(lambda x:E[x])]+[dev(lambda x:cmd(x)[i]) for i in range(3)]+[dev(lambda x:O(nxt[x]))]
    h=max((age(xs,d) for xs in conflicts.values()),default=0)
    stats.append([B,healthy,len(g),sum(map(len,g.values())),*[cnt[j] for j in range(1,5)],len(conflicts),*signatures,h])
    if not conflicts or B not in (3,10):continue
    sample=max(conflicts,key=lambda y:len(g[y]))
    certs.append([B,healthy,encode(sample),' '.join(map(encode,g[sample]))])
    for m in sorted(set([h,20,72])):
        key={x:v[:m] for x,v in d.items()}
        adj=graph(conflicts,key)
        col,w=greedy(adj)
        colstats.append([B,healthy,m,len(adj),sum(map(len,adj.values()))//2,max(cnt),w,max(col.values())+1])
        print('graph',colstats[-1],flush=True)
        for ys,xs in conflicts.items():assert len({col[key[x]] for x in xs})==len(xs)
        if m==h:
            color.extend([B,healthy,m,signed(v),c] for v,c in sorted(col.items()))
    if B==10 and healthy:
        for y,xs in sorted(conflicts.items()):
            for x,z in pairs(sorted(xs)):
                edges.append([encode(y),encode(x),encode(z),int(y in (x,z)),int(clean[x]!=clean[z]),depth(d[x],d[z]),depth(E[x],E[z]),depth(future[x],future[z]),int(cmd(x)[1]!=cmd(z)[1]),int(cmd(x)[2]!=cmd(z)[2]),int(O(nxt[x])!=O(nxt[z]))])
write('fibres.csv','budget add_clean live states size1 size2 size3 size4 ambiguous distinct_parent distinct_E distinct_d_now distinct_types_now distinct_placed_now distinct_next_mask past_depth',stats)
write('graph.csv','budget add_clean m vertices edges max_fibre degeneracy colours',colstats)
write('colours.csv','budget add_clean m newest_first colour',color)
write('lower.csv','budget add_clean Y goals',certs)
write('edges.csv','Y X Z one_healthy cross_orbit lag_d lag_E next_d types_diff placed_diff next_mask_diff',edges)
