from exact import *
# 3x3 first-order field coherence matrix, normal operator <a_i†a_j>.
def one(x):
    d={}
    for (w,r,n),a in x.items():
        if sum(n)==1:
            j=n.index(1);d.setdefault((w,r),[0,0,0])[j]=a
    return d
D2=[one(col[2])for col in cols]
G=[[Matrix(L,L,lambda a,b: Q(sum(va[i]*D2[b].get(k,[0]*3)[j] for k,va in D2[a].items()),4*14**4)) for j in range(3)]for i in range(3)]
assert sum([G[i][i]for i in range(3)],zeros(L))==M
def normal(r):
    q=Matrix(3,3,lambda i,j:simplify((G[i][j]*r).trace()))
    assert q==q.H
    return q
def pol(v):
    W=normal(v);k=simplify(W.trace())
    return dict(K=dump(W),k=str(k),rank=W.rank(),purity=str(simplify((W*W).trace()/k**2)),spectrum=sorted([float(simplify(z/k).evalf().as_real_imag()[0])for z,n in W.eigenvals().items()for _ in range(n)]))
point={'mix':diag(*weights),'min':low*low.H,'max':high*high.H}
for a,b in it.product([1,-1],repeat=2):
    h=Matrix([a*I,1,-1-b*I,b*I,-1-a*I])/sqrt(7)
    point['pattern'+str((a,b))]=h*h.H
for j,word in enumerate(labels):point[word]=eye(5)[:,j]*eye(5)[j,:]
stats={k:pol(r) for k,r in point.items()}
print(json.dumps(stats))
json.dump(stats,open(out/'modes.json','w'),indent=2)
# Universally rank-three? Positive definiteness of the two-step emission map from
# "mode direction x input" to distinguishable final contacts is sufficient.
B=Matrix.vstack(*[Matrix.hstack(*row) for row in G])
print('rank',B.rank(),'null',B.nullspace(),flush=True)
json.dump(dict(rank=B.rank(),tensor=dump(B),null=[dump(z)for z in B.nullspace()]),open(out/'tensor.json','w'),indent=2)
