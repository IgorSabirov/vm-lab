from find import *
import sympy as s
K=Kernel(2,1,'joint')
V=[{K.name(w):E}for w in ['BC','EC','FC']]
r={};rs=[];ids=[];matrix=[]
for t in range(18):
    a=row(V)
    if rank_add(r,a[:8]):
        matrix.append([s.Rational(y,256**t) for y in a[:8]])
        ids.append(-t)
    rs.append((-t,len(r),*(len(v)for v in V), *(len(V[i].keys()&V[j].keys())for i,j in [(0,1),(0,2),(1,2)])))
    if len(r)==8:break
    V=[K.power(v,-1)for v in V]
m=s.Matrix(matrix)
print(ids,m.det(),max(sum(map(abs,m.inv().row(i)))for i in range(8)))
out=Path(sys.argv[1])if len(sys.argv)>1 else root/'data'
out.mkdir(exist_ok=True,parents=True)
save(out/'backward.csv','t rank s1 s2 s3 intersection12 intersection13 intersection23',rs)
