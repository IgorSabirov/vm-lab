"""Extract operators from discovered tables, then run exact diagnostics."""
import csv,json
from pathlib import Path
from itertools import permutations, product
import sympy as s

P=Path(__file__).resolve().parent
I=s.eye(3)
i=s.I
assert __debug__

def comm(a,b):return a*b-b*a

def rank(ms):
    return s.Matrix.hstack(*(a.reshape(9,1) for a in ms)).rank() if ms else 0

def lie(gens):
    # Integer Hermitian input. Real span of anti-Hermitian matrices.
    # For anti-Hermitian matrices, real independence implies complex independence.
    basis=[]
    def add(m):
        assert m.H==-m and m.trace()==0
        if rank(basis+[m])>len(basis):basis.append(m)
    for m in gens:
        add(i*(3*m-s.trace(m)*I))
    sizes=[len(basis)]
    while True:
        old=basis[:]
        for idx,m in enumerate(old):
            for n in old[:idx]:add(comm(m,n))
        if len(old)==len(basis):return sizes
        sizes.append(len(basis))

def assoc(gens):
    basis=[I]
    for a in basis:
        for b in gens:
            if rank(basis+[a*b])>len(basis):basis.append(a*b)
    return len(basis)

def mat(word):
    assert word[0]=='0' and sorted(word)==list('0123')
    return I[:,[int(k)-1 for k in word[1:]]]

def extract():
    # Candidate tables are inferred without specifying the exchanged indices.
    data=json.loads((P/'m1/clean.json').read_text())
    group=next(a for a in data if (a['m'],a['w'],a['h'])==(1,2,4))
    free=group['full_checks']
    a=min(free.values(),key=lambda x:x['phases'][0]['at'])
    b=next(q for q in free.values() if q['p']==a['x'] and q['x']==a['p'])
    u,v=map(lambda x:mat(x['runs'][0]['word']),(a,b))
    left,right=map(lambda x:mat(x['phases'][0]['word']),(a,b))
    assert all(r['phases'][0]['swap_layers'] for r in [a,b])
    assert right*left==u and left*right==v
    two=json.loads((P/'v/verified.json').read_text())
    assert mat(two['U'])==u and mat(two['W'])==v
    assert mat(two['C'])==right.T and mat(two['D'])==left
    return u,v,left,right

def omt():
    # Fixed weight is population count on the two bits. Ignore zero table.
    ps=[p for p in permutations(range(3)) if all((k+1).bit_count()==(p[k]+1).bit_count() for k in range(3))]
    sol=[]
    for v in product((-1,0,1),repeat=9):
        if not any(v):continue
        h=[v[j:j+3]for j in (0,3,6)]
        if h!=list(zip(*h)) or any({-1,1}<=set(r) for r in h):continue
        for p in ps:
            if all(h[a][p[b]]==-h[b][p[a]] for a,b in product(range(3),repeat=2)):
                sol.append((s.Matrix(h),I[:,list(p)]))
    assert len(sol)==2
    return max(sol,key=lambda e:e[0][0,0])

def main():
    U,W,D,C=extract()
    H,Pi=omt()
    assert D==Pi
    relabel=[p for p in permutations(range(3)) if I[:,list(p)]*Pi==D*I[:,list(p)]]
    assert len(relabel)==2
    # Recover off-block entries from the measured permutations, without choosing a pair.
    X,Y=(comm(H,comm(H,r))for r in (U,W))
    g=H*Pi
    assert comm(X,Y)==g and Pi*X*Pi==Y
    assert U*W!=W*U and Pi*U*Pi==W and rank([U,W])==2
    # Only now compare to the conventional named Gell-Mann matrices.
    E=lambda a,b:I[:,a-1]*I[b-1,:]
    l1,l2=E(1,2)+E(2,1),-i*(E(1,2)-E(2,1))
    l4,l5=E(1,3)+E(3,1),-i*(E(1,3)-E(3,1))
    l6,l7=E(2,3)+E(3,2),-i*(E(2,3)-E(3,2))
    q=3*H**2-2*I
    assert X==l4 and Y==l6 and g==i*l2
    assert comm(H,X)==i*l5 and comm(H,Y)==-i*l7
    assert comm(q,X)==3*i*l5 and comm(q,Y)==3*i*l7 and comm(H,g)==2*l1
    assert comm(l5,l7)==g and Pi*l5*Pi==l7 and Pi*l1*Pi==l1
    assert Pi*l2*Pi==-l2 and Pi*H*Pi==-H and Pi*q*Pi==q
    assert (-Pi).det()==1 and (-Pi).H*(-Pi)==I
    assert rank([l1,l2,H,X,l5,Y,l7,q])==8
    # Matrix acts on columns. D_phase C D_phase^(-1) C^(-1)
    # has exponents h_after - h_before. No choice of a numerical root needed.
    exps=[int(H[k,k])%3 for k in range(3)]
    def order(P):
        return [list(P[:,j]).index(1) for j in range(3)]
    def lag(P):
        return [(exps[k]-exps[j])%3 for j,k in enumerate(order(P))]
    assert lag(C)==[1]*3 and lag(C.T)==[2]*3
    agg=dict(independent_actions=rank([U,W]),observable_basis=rank([l1,l2,H,X,l5,Y,l7,q]),
        pi_assignments=[[j+1 for j in p] for p in relabel],
        associative={'U_W':assoc([U,W]),'H_Pi':assoc([H,Pi]),'U_W_H':assoc([U,W,H])},
        lie_diagnostic={'U_W':lie([U,W]),'U_W_H':lie([U,W,H]),'U_H':lie([U,H]),'W_H':lie([W,H])},
        clock_shift_exponents={'m1':lag(C),'m2':lag(C.T)},
        U=order(U),W=order(W),C=order(C),D=order(D),indexing='zero-based images in U,W,C,D',
        commutator_signs=['[H,l4]=i*l5','[H,l6]=-i*l7','[l4,l6]=[l5,l7]=H*Pi'])
    assert list(agg['associative'].values())==[5,5,9]
    assert agg['lie_diagnostic']['U_W_H'][-1]==8
    print(json.dumps(agg,indent=2))
if __name__=='__main__':main()
