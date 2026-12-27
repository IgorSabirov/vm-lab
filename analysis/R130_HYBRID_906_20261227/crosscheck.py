"""Finite algebra on 16 masks and a separate three-state comparison. Python 3.10+."""
import csv, json
from fractions import Fraction
from pathlib import Path
from itertools import product
root = Path(__file__).resolve().parent
def read(name):
    return json.loads((root/name).read_bytes())
def fmt(v):
    return ''.join('%X' % i for i in v)
def comp(a,b):
    return [a[i] for i in b]
def blocks(*ops):
    # Diagonal projectors isolate a single matrix unit for each reachable pair.
    pairs={(i,i) for i in range(16)}
    while True:
        new=pairs|{(s,op[t]) for s,t in pairs for op in ops}
        if new==pairs:break
        pairs=new
    assert all((t,s) in pairs for s,t in pairs)
    sets=sorted({tuple(t for t in range(16) if (s,t) in pairs) for s in range(16)})
    assert sum(len(x)**2 for x in sets)==len(pairs)
    return dict(orbits=list(map(fmt,sets)),dimension=len(pairs))
def perm(p):return [int(i==p[j])for i,j in product(range(3),repeat=2)]
def herm(m):
    # Store M as (q,A), M=i**q A, with an integer real A.
    tr=sum(m[::4])
    return 1,[3*x-tr*int(k%4==0)for k,x in enumerate(m)]
def bracket(m,n):
    (u,a),(v,b)=m,n
    return (u+v)%2,[(-1 if u+v==2 else 1)*sum(a[3*i+k]*b[3*k+j]-b[3*i+k]*a[3*k+j]for k in range(3))for i,j in product(range(3),repeat=2)]
def lie(gens):
    # Exact real rank of skew-Hermitian matrices with rational components.
    basis=[];pivots={}
    def add(z):
        q,a=z
        assert not sum(a[::4])
        assert all(a[3*i+j]==(1 if q else -1)*a[3*j+i] for i,j in product(range(3),repeat=2))
        row=list(map(Fraction,[0]*(9*q)+a+[0]*(9*(1-q))))
        for i,b in pivots.items():
            c=row[i]
            row=[x-c*y for x,y in zip(row,b)]
        if any(row):
            k=next(i for i,x in enumerate(row)if x)
            pivots[k]=[x/row[k]for x in row];basis.append(z)
    for g in gens:add(herm(g))
    ranks=[len(basis)]
    while True:
        old=basis[:]
        for i,m in enumerate(old):
            for n in old[:i]:add(bracket(m,n))
        if len(basis)==len(old):return ranks
        ranks.append(len(basis))

def main():
    previous=read('PR302_algebra.json')
    data=read('Structure_906/discovery.json')
    a=read('Structure_906/recovered.json')
    assert a==read('Uniqueness_906/recovered.json')
    assert a['counts'][-2:]==[4,1]
    L=[int(x,16) for x in next(row[1] for row in a['final_two_radii'] if row[0]==19)]
    assert sorted(L)==list(range(16))
    R=[int(f'{i:04b}'[::-1],2) for i in range(16)]
    algebras={'R':blocks(R),'L':blocks(L),'R_and_L':blocks(R,L)}
    assert [v['dimension']for v in algebras.values()]==[28,38,48]
    assert algebras['R_and_L']['orbits']==['0','1248','3CF','5A','6BD','79E']
    equal=[3,12,15]
    Pi,C=([equal.index(M[s])for s in equal]for M in [R,L])
    U,W=comp(C,Pi),comp(Pi,C)
    assert [Pi,C,U,W]==[previous[k]for k in ('D','C','U','W')]
    h=data['selected_diagonal']
    assert [h[Pi[i]] for i in range(3)]==[-x for x in h]
    assert h==[u-v for u,v in data['sensitivity']]
    H=[h[i] if i==j else 0 for i,j in product(range(3),repeat=2)]
    assert [H,Pi] in data['weight_preserving']
    ranks={'U_W':lie([perm(U),perm(W)]),'U_W_H':lie([perm(U),perm(W),H])}
    assert all(previous['lie_diagnostic'][k]==v for k,v in ranks.items())
    def exponents(p):return [(h[i]-h[p.index(i)])%3 for i in range(3)]
    exp=[exponents(C),exponents(comp(C,C))]
    assert exp==[previous['clock_shift_exponents'][x]for x in ('m1','m2')]==[[1]*3,[2]*3]
    found={int(row['pre_L_mask'],16)for row in csv.DictReader((root/'Structure_906/46.csv').read_text().splitlines())if row['pre_L_mask']}
    assert found=={i for i in range(16) if i&5 and i&10}
    return dict(input_order='0123456789ABCDEF',recovered=fmt(L),bit_reverse=fmt(R),
                with_all_mask_projectors=algebras,contact_inputs_46=fmt(sorted(found)),
                indexing='zero-based images on [3,C,F], acting on columns',
                Pi=Pi,C=C,U=U,W=W,H=h,phase_commutator_mod3=exp,lie_ranks=ranks)
if __name__=='__main__':
    assert __debug__
    print(json.dumps(main(),indent=2))
