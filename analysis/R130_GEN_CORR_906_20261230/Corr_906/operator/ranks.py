"""Exact test of observability in Z restricted to imaginary off-diagonal inputs.
Also enumerate possible bond parities for connected hopping graphs."""
from paths import *
pairs=list(combinations(range(5),2))
target=[total(7,i,j) for i,j in pairs]
rows=[]
for k in range(1,8):
    project=defaultdict(lambda:[0]*10)
    for nodes in combinations(range(7),k):
        S=frozenset(nodes)
        for e,(i,j) in enumerate(pairs):
            a,b=dark[i],dark[j]
            if a-S!=b-S:continue
            u,v=words(a&S),words(b&S)
            project[nodes,min(u,v),max(u,v)][e]=1 if u<v else -1
    rank=sp.Matrix(list(project.values()) or [[0]*10]).rank()
    augmented=sp.Matrix(list(project.values())+[target]).rank()
    valid=rank==augmented
    assert valid==(k>=4)
    rows.append((k,comb(7,k),rank,augmented,int(valid)))
write('rdm','size subsets imaginary_rank with_target_rank determined',rows)
bs=[]
for ex in product(range(3),repeat=7):
    if any((ex[j-1]+ex[j])%2!=int(j!=0)for j in range(7)):continue
    # Check graph connectivity onto sites 2,...,7
    reached={1}
    for _ in range(7):
        for j,e in enumerate(ex):
            k=(j+1)%7
            if e and ({j,k}&reached):reached|={j,k}
    if set(range(1,7))<=reached:bs.append((sum(ex),*ex))
assert min(bs)[0]==7 and sum(row[0]==7 for row in bs)==1
write('parity','minimum T12 T23 T34 T45 T56 T67 T71',sorted(bs))
