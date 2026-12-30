"""Exact separation of the two time orientations on the measured basis. No time series used for calibration."""
import sys,math,csv,collections,itertools as it,numpy as np
from pathlib import Path
from fractions import Fraction as F
import sympy as sy
out=Path(sys.argv[1])
def read(f):
    d={}
    for r in csv.DictReader(open(out/(f+'.csv'))):
        d.setdefault(r['start'],{})[r['lower'],r['raise']]=F(r['c7'])
    return d
D=read('full');keys=list(next(iter(D.values())).keys())
names=list(D);assert len(D)==35 and len(keys)==70
rows=[]
for control in ['full','freeze','hopping','noN','noV','noT']:
    d=read(control);z=[[d[n][k] for k in keys] for n in names]
    diff=sum(d[n][k]!=D[n][k] for k in keys for n in names)
    if control in ['freeze','noN']:assert diff==0
    if control=='noV':assert d==read('hopping')
    if control=='noT':assert not any(any(g)for g in z)
    V=np.array([[int(x*192) for x in row]for row in z],np.int64)
    assert all(F(int(v),192)==q for row,g in zip(V,z)for v,q in zip(row,g))
    # Collinearity by the exact equality case of Cauchy-Schwarz.
    B=V@V.T;N=B.diagonal()
    assert int(abs(B).max())**2<2**63
    col=np.triu((B*B==N[:,None]*N[None,:]),1)
    rank=sy.polys.matrices.DomainMatrix.from_Matrix(sy.Matrix(V)).rank()
    print(control,'rank',rank,'7th coefficients nonzero',np.count_nonzero(V),'collinear',np.sum(col),'negative',np.sum(col&(B<0)),'diff',diff,flush=True)
    rows.append([control,rank,np.count_nonzero(V),np.count_nonzero(N),int(np.sum(col&(B<0))),int(np.sum(col&(B>0))),diff])
    if control=='full':
        assert not np.any(col) and min(N)>0
        cos=B/np.sqrt(N[:,None]*N[None,:]);np.fill_diagonal(cos,0)
        print('largest absolute cosine',np.max(abs(cos)))
        # Reflections and rotations of the seven carrier names; reorder and conjugate matrix elements consistently.
        tag=0
        for s,b in it.product([1,-1],range(7)):
            def mapword(w):return ''.join(sorted(str(1+((int(t)-1)*s+b)%7)for t in w))
            R=[]
            for a,y in keys:
                j,k=mapword(a),mapword(y)
                R.append((keys.index((j,k)),1) if (j,k) in keys else (keys.index((k,j)),-1))
            U=V[:,[k for k,_ in R]]*np.array([a for _,a in R])
            T=V@U.T
            tag+=int(((T<0)&(T*T==N[:,None]*N[None,:])).sum())
        print('negative-ray matches with arbitrary D7 naming',tag)
        # Test absorbability of the direction by local phase rotations mod 2pi.
        # For each state require (A theta)=1/2 (mod 1). Hermite criterion via lattice basis.
        from sympy.matrices.normalforms import hermite_normal_form
        status=[]
        for n,x in enumerate(names):
            q=np.flatnonzero(V[n])
            A=sy.Matrix([[(1 if str(j)in keys[i][0]else -1 if str(j)in keys[i][1]else 0)for j in range(1,8)] for i in q])
            aug=A.row_join(sy.ones(A.rows,1))
            # all integer relations have even sum iff last column of HNF of transpose has even bottom.
            H=hermite_normal_form(aug.T)
            # H columns generate ((A^T)m, 1^T m) in Z^8. Detect an odd element over the origin.
            if H.cols==A.rank():good=True;g=0
            else:
                K=H[:-1,:].nullspace()[0]
                v=K*math.lcm(*(int(sy.denom(el))for el in K))
                v=v/math.gcd(*(abs(int(el))for el in v))
                g=abs(int((H*v)[-1]));good=(g%2==0)
            status.append([x,len(q),int(N[n]),A.rank(),g,int(good)])
        print('local gauges allowing sign inversion',sum(s[-1]for s in status),flush=True)
        with open(out/'gauge.csv','w')as f:
            w=csv.writer(f);w.writerow('input nonzero norm2_scaled rank gcd sign_can_flip'.split());w.writerows(status)
with open(out/'scan.csv','w')as f:
    w=csv.writer(f);w.writerow('law rank nonzero active_initials opposite_distinct coincident_distinct changed'.split());w.writerows(rows)
