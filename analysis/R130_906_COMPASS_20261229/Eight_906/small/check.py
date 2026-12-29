"""Exact 23?2 test. Coordinate convention x=(rho11,rho22,Re rho12,Im rho12,...,Im rho23)."""
from find import *
import sympy as s
sys.path.insert(0,str(root.parent/'engine'))
import internal as q
r=q.r
out=Path(sys.argv[1])if len(sys.argv)>1 else root/'data'
out.mkdir(exist_ok=True,parents=True)
def G(z):
    w=q.word(z)
    return '3' in w or 'C' in w or '12' in w+w[:1] or '84' in w+w[:1]
def reevaluate():
    cert={}
    for d in [1,-1]:
        V=[{r.initial(w):r.ONE}for w in ['BC','EC','FC']]
        for t in range(11):
            if t:V=[q.step(v,'joint',True,d==-1,False,2)for v in V]
            for i,j in product(range(3),repeat=2):
                assert dot(tuple(conj(a)for a in V[i].values()),tuple(V[j].get(z,O) for z in V[i]))==(256**t*int(i==j),0)
            # A second calculation using probabilities of superposed inputs.
            def p(u,v={},a=O):
                return sum(norm(add(u.get(z,O),mul(a,v.get(z,O))))for z in u.keys()|v.keys()if G(z))
            x,y,b=[p(v)for v in V]
            b2=[p(V[i],V[j],a)-p(V[i])-p(V[j]) for i,j in [(0,1),(0,2),(1,2)]for a in [E,(0,-1)]]
            cert[d*t]=(x-b,y-b,*b2,b)
    return cert
A=test([10,12],10,fast=False); raw={a[0]:a[-1]for a in A}
assert raw==reevaluate()
rows={t:[s.Rational(x,256**abs(t))for x in r0]for t,r0 in raw.items()}
save(out/'effect.csv','time rho11 rho22 Re12 Im12 Re13 Im13 Re23 Im23 offset',[(t,*rows[t])for t in sorted(rows)])
def rank(times):
    m=s.Matrix([rows[t][:8]for t in times])
    return m.rank()
rs=[(h,rank(range(h+1)),rank(range(-h,1)),rank(range(-h,h+1)))for h in range(11)]
assert rs[-2]==(9,7,4,8) and rs[-1]==(10,8,4,8)
save(out/'rank.csv','h forward backward both',rs)
result=[];examples=[]
for ty,times in [('both',list(rows)),('forward',list(range(11)))]:
    pivot=s.Matrix([rows[t][:8]for t in times]).T.rref()[1]
    idx=[times[i]for i in pivot]
    m=s.Matrix([rows[t][:8]for t in idx]);b=s.Matrix([rows[t][-1] for t in idx])
    if ty=='both':assert m.det()==s.Rational(11,2**38)
    inv=m.inv();growth=max(sum(map(abs,inv.row(i)))for i in range(8))
    result.append((ty,' '.join(map(str,idx)),m.det(),growth))
    save(out/('inverse_'+ty+'.csv'),'coordinate '+' '.join('t'+str(t)for t in idx),[(k,*inv.row(i))for i,k in enumerate('rho11 rho22 Re12 Im12 Re13 Im13 Re23 Im23'.split())])
    z=s.Matrix([1,2+s.I,-2+s.I]);rho=(z*z.H/11).expand()
    v=s.Matrix([rho[0,0],rho[1,1],*(y for i,j in [(0,1),(0,2),(1,2)]for y in rho[i,j].as_real_imag())])
    p=m*v+b
    assert all(0<=a<=1 for a in p) and inv*(p-b)==v
    for t,a in zip(idx,p):examples.append((ty,t,a))
save(out/'certificate.csv','selection times determinant norm_inverse_infinity',result)
save(out/'example.csv','selection time probability',examples)
print(result)
H=s.Matrix([[0,6-12*s.I,22],[6+12*s.I,0,3+s.I],[22,3-s.I,0]])
assert H==H.H and H.trace()==0
for sig in [-1,1]:
    rho=s.eye(3)/3+sig*H/128
    assert all(rho[:k,:k].det()>0 for k in [1,2,3])
v=s.Matrix([0,0,6,-12,22,0,3,1])
assert s.Matrix([rows[t][:8]for t in range(10)]).nullspace()==[v]
assert s.Matrix([rows[t][:8]for t in range(-9,1)]).nullspace()==[s.eye(8)[:,i]for i in (2,3,6,7)]
diff=[]
for t in sorted(rows):
    m=s.Matrix([rows[t][:8]])
    c=rows[t][-1]+(m[0]+m[1])/3
    eps=(m*v)[0]/128
    diff.append((t,c+eps,c-eps,2*eps))
delta={t:d for t,_,_,d in diff}
assert delta[-4]==-s.Rational(11,512) and delta[10]==s.Rational(5,65536)
save(out/'witness.csv','time p_plus p_minus difference',diff)
