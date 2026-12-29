"""An independent external teleportation experiment using the 906 contact.
All complex numerators are Gaussian integers; matrix scales are explicit.
"""
from fractions import Fraction as F
from itertools import product
import json
import law

if not __debug__: raise RuntimeError("Use Python without -O.")
C=(1,4,5)
I=range(3)
pairs=list(product(I,I))
D=((0,0),(1,1))
N=tuple(x for x in pairs if x not in D)
O=law.O
add,mul,conj,norm=law.add,law.mul,law.conj,law.norm
def make(f):
    return tuple(tuple(f(i,j) for j in I) for i in I)
def ident(k):
    return make(lambda i,j:(k*int(i==j),0))
def shift(n):
    return make(lambda i,j:(int(i==(j+n)%3),0))
def adj(A):
    return make(lambda i,j:conj(A[j][i]))
def transpose(A):
    return make(lambda i,j:A[j][i])
def dot(A,B):
    return make(lambda i,j:law.dot(A[i],tuple(B[k][j] for k in I)))
def hs(A,B):
    M=dot(adj(A),B)
    return tuple(sum(M[k][k][l] for k in I) for l in range(2))
def total(mats):
    mats=list(mats)
    return make(lambda i,j:tuple(sum(M[i][j][l] for M in mats) for l in range(2)))
def scalar(z,A):
    return make(lambda i,j:mul(z,A[i][j]))
def partial(A):
    piv={}
    for row in A:law.append_rank(piv,row)
    return len(piv)
def label(pair):
    return ''.join(str(i+1) for i in pair)
def block(lawname):
    # Q[i,j]_{k,a} = <ij|L|ak>. Each returned matrix is 4 Q.
    q={xy:[[O]*3 for _ in I] for xy in pairs}
    for a,k in pairs:
        for mask,v in law.gate(C[a]+2*C[k],lawname,1):
            i,j=C.index(mask&5), C.index((mask&10)//2)
            q[i,j][k][a]=add(q[i,j][k][a],v)
    return {x:tuple(map(tuple,m)) for x,m in q.items()}
def product_factor(name):
    # W times 2, either V or M_s.
    if name=='G':return scalar((2,0),shift(1))
    s=1 if name=='plus' else -1
    a,b=(s,s),(s,-s)
    return ((O,a,b),((2,0),O,O),(O,b,a))
def joint_complete(Q,r):
    # Complete a partial isometry up to phase to a unitary. Scale 4.
    A=scalar((1,-1) if r==2 else (1,0),Q)
    zzrow=[i for i in I if all(v==O for v in A[i])]
    zzcol=[j for j in I if all(A[i][j]==O for i in I)]
    assert len(zzrow)==len(zzcol)==3-r
    return total([A,make(lambda i,j:(4*int((i,j) in list(zip(zzrow,zzcol))),0))])
def solve(name):
    Q=block(name)
    ranks={x:partial(Q[x]) for x in pairs}
    for x,y in product(pairs,repeat=2):
        assert hs(Q[x],Q[y])==(16*int(x==y),0)
    for x in pairs:
        g=dot(adj(Q[x]),Q[x])
        assert scalar((ranks[x],0),dot(g,g))==scalar((16,0),g)
    if name=='joint':
        assert sorted(ranks.values())==[1]*5+[2]*4
        Vd=total([Q[1,1],scalar((1,-1),Q[0,0])])
        Vn=scalar((4,0),shift(1))
        W=product_factor('plus')
        Vf={x:(joint_complete(Q[x],ranks[x]) if ranks[x]==2 else
               dot(dot(transpose(W),shift(x[1]-x[0])),W)) for x in pairs}
    else:
        W=product_factor(name)
        assert dot(adj(W),W)==ident(4)
        def change(A):
            return dot(dot(transpose(W),A),W)
        for i,j in pairs:
            assert Q[i,j]==change(make(lambda k,a:(int((k,a)==(j,i)),0)))
        Vd,Vn=change(ident(1)),change(shift(1))
        Vf={(i,j):change(shift(j-i)) for i,j in pairs}
    def read(groups):
        rows=[]
        score=0
        for group,V,upper in groups:
            assert dot(adj(V),V)==ident(16)
            achieved=sum(F(norm(hs(V,Q[x])),256) for x in group)
            assert achieved==upper
            effect=total(dot(adj(Q[x]),Q[x]) for x in group)
            rows.append(dict(group=list(map(label,group)),R_times4=adj(V),effect_times48=effect,
                             score_upper=upper,score_achieved=int(achieved)))
            score+=achieved
        assert total(row['effect_times48'] for row in rows)==ident(48)
        Fe=score/27
        Fav=(3*Fe+1)/4
        return dict(Fe=str(Fe),Favg=str(Fav),corrections=rows)
    coarse=read([(D,Vd,min(3,sum(ranks[x] for x in D))),(N,Vn,3)])
    masks=read([((x,),Vf[x],ranks[x]) for x in D]+[(N,Vn,3)])
    resolved=read([((x,),Vf[x],ranks[x]) for x in pairs])
    assert coarse['Fe']==masks['Fe']==('2/9' if name=='joint' else '5/27')
    assert resolved['Fe']==('13/27' if name=='joint' else '1/3')
    return dict(Q_times4={label(x):Q[x] for x in pairs},ranks={label(x):ranks[x] for x in pairs},
                binary=coarse,split_types=masks,full=resolved)
law.check_local()
print(json.dumps({name:solve(name) for name in ('G','plus','minus','joint')},sort_keys=True,separators=(',',':')))
