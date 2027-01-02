from common import *
def clique(edges,seq,k):
    if not k:return ()
    for i,x in enumerate(seq):
        r=clique(edges,[z for z in seq[i+1:] if z in edges[x]],k-1)
        if r is not None:return (x,)+r
def odd(edges):
    for v in sorted(edges):
        path={v:[v]};front=[v]
        while front:
            u=front.pop(0)
            for x in sorted(edges[u]):
                if x not in path:
                    path[x]=path[u]+[x];front.append(x)
                elif len(path[u])%2==len(path[x])%2:
                    p=path[u];q=path[x]
                    while len(p)>1 and len(q)>1 and p[1]==q[1]:p=p[1:];q=q[1:]
                    return p+q[:0:-1]
rows=[]
for b,h,m in [(3,0,25),(3,1,72),(10,0,72),(10,1,72)]:
    A=C.defaultdict(set);reference={}
    for y,xs in sorted(fibres(b,h).items()):
        for x,z in pairs(xs):
            i,j=d[x][:m],d[z][:m];A[i].add(j);A[j].add(i)
            reference[i,j]=[encode(y),encode(x),encode(z)]
            reference[j,i]=[encode(y),encode(z),encode(x)]
    if m==25:
        seq=odd(A);assert len(seq)%2
        ks=list(zip(seq,seq[1:]+seq[:1]));name='odd_cycle'
    else:
        seq=clique(A,sorted(A),4)
        if seq is None:continue
        ks=list(pairs(seq));name='K4'
    print(b,h,name,len(ks))
    for i,j in ks:rows.append([b,h,m,name,seq.index(i),seq.index(j),*reference[i,j],signed(i),signed(j)])
write('colour_witness.csv','budget add_clean m kind vertex1 vertex2 Y X Z past_X past_Z',rows)
