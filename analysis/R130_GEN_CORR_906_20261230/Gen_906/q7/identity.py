"""Additional exact controls. Antiunitary symmetry, fixed occupation, modal direction."""
import json,sympy as s,sys,itertools as it
from pathlib import Path
dst=Path(sys.argv[1])
Q=s.Rational
r=json.load(open(dst/'certificate.json'));r7=json.load(open(dst/'odd.json'));G=s.Matrix(json.load(open(dst/'tensor.json'))['tensor'])
M=s.Matrix(r['order4']);T=s.Matrix(r7['order7'])
e=s.ones(3,1)
J=s.kronecker_product(e,s.eye(5))
B=J.T*G*J/3
assert G.rank()==15 and G==G.T and B==s.diag(4,2,2,4,2)/147
p=s.Matrix([1,1,2,1,2])/7
P=s.diag(*p)
x=s.Matrix(json.load(open('inputs/Q7_Tick/base/original/rewiring_positions.json'))[0]['first_ring'])
assert x*e==s.zeros(7,1)
assert all(list(x[i,:])==list(x[(-i)%7,::-1]) for i in range(7))
w=r['basis']
perm=[w.index(''.join(sorted(str((1-int(z))%7+1)for z in u))) for u in w]
assert perm==[3,1,4,0,2]
R=s.eye(5)[perm,:]
assert R.T*M*R==M and R.T*T*R==T
states=[]
for a,b in it.product([-1,1],repeat=2):
    z=s.Matrix([a*s.I,1,-1-b*s.I,b*s.I,-1-a*s.I])/s.sqrt(7)
    l=s.simplify((z.H*M*z)[0]);o=s.simplify((z.H*T*z)[0])
    assert l==Q(611,1372) and o==Q(11,1120)*(a+b)
    if a==-b:assert R*z==z.conjugate()
    states.append([a,b,str(l),str(o)])
# A second proof of distinct direction signatures, with zero local bias at every port.
assert (B*P).trace()==Q(6,343)
assert s.simplify((T*P).trace())==0
wmin=Q(611,1372);wmax=Q(1199,1372)+2*s.sqrt(2)/7
data=dict(letters=w,permutation=perm,normal=str((B*P).trace()),fixed_marginal_chiral=states,ratio=float(wmax/wmin),thresholds={'min':str(wmin),'mean':str((M*P).trace()),'max':str(wmax)})
json.dump(data,open(dst/'identity.json','w'),indent=2)
print(data)
