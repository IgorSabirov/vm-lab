"""Independent finite-dimensional full rank cross-check, using only X on shell <= 3."""
import numpy as np,sympy as s,sys,json
from pathlib import Path
sys.path.insert(0,'inputs/Q7_Tick/src')
from evolution import build,words,shell
out=Path(sys.argv[1]); q=json.load(open(out/'tensor.json'))
G=s.Matrix(q['tensor'])
A,_,v,d,(mo,geo,load,fo,n)=build(3,2,True)
ids=np.flatnonzero((load[:,0,:]**2).sum(1)<1e-20)
def gram(a):
    Y=a@a[:,ids*d].toarray()/2
    J=np.stack([np.flatnonzero((shell(3)[mo]==e).all(1))for e in np.eye(3,dtype=int)])
    T=np.column_stack([Y.reshape(35,d,5)[:,ix].reshape(-1,5) for ix in J])
    val=T.T@T
    assert abs((val*784)-np.round(val*784)).max()<1e-10
    return s.Matrix(np.round(val*784).astype(int))/784
assert gram(A)==G and G==G.T
N=s.ones(3,1);J=s.kronecker_product(N,s.eye(5))
B=J.T*G*J/3
def char(G):
    return dict(rank=G.rank(),det=str(G.det()),diag=[str(G[j,j])for j in range(G.rows)],eigenvalues=np.linalg.eigvalsh(np.array(G,float)).tolist())
M=char(G);M.update(normal=char(B),normal_matrix=s.srepr(B),normal_values=[[str(t)for t in r]for r in B.tolist()])
assert G.rank()==15 and B.rank()==5
def filter_map(which):
    D=A.tocoo(copy=True)
    if which=='freeze':y=geo[D.row%d]!=geo[D.col%d]
    if which=='nohop':y=D.row//d!=D.col//d
    if which=='g0':y=n[D.row%d]!=n[D.col%d]
    D.data[y]=0
    return gram(D.tocsr())
for c in ['freeze','nohop','g0']:
    W=filter_map(c)
    M[c]=char(W)
    M[c]['normal_rank']=(J.T*W*J).rank()
assert M['freeze']['normal_rank']==M['g0']['rank']==0
assert G==filter_map('freeze')+filter_map('nohop')
print(M,flush=True)
json.dump(M,open(out/'rank.json','w'),indent=2)
