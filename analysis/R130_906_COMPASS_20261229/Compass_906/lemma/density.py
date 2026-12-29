"""Exact finite certificate for the identity component with selectable local gates.
All complex entries are pairs of integers. Pure Python 3.10+, no floats.
"""
from itertools import product
import json
import law as q
if not __debug__:raise RuntimeError('Run with assertions enabled')
I=range(3)
pairs=list(product(I,I))
def matrix(a):return tuple(tuple(a[3*i+j]for j in I)for i in I)
def flat(M):return tuple(M[i][j] for i,j in pairs)
def adj(M):return matrix([q.conj(M[j][i])for i,j in pairs])
def times(A,B):return matrix([q.dot(A[i],tuple(B[k][j]for k in I))for i,j in pairs])
def scale(A,k):return matrix([q.mul((k,0),a)for a in flat(A)])
def equals_scalar(A,k):return all(A[i][j]==(k*int(i==j),0)for i,j in pairs)
def tr(A):return sum(A[i][i][0]for i in I),sum(A[i][i][1]for i in I)
def block(law,contact):
    # Matrix of one local L in colour order (1,2,3).
    # B is empty or colour 1. The exact amplitudes in law.py have denominator 4.
    data=[q.O]*9
    for j,m in enumerate((1,4,5)):
        for mask,c in q.gate(m+2*contact,law,1):
            assert (mask&10)==8*contact
            i=(1,4,5).index(mask&5)
            data[3*i+j]=q.add(data[3*i+j],c)
    return matrix(data)
def one(law):
    S=block(law,0)
    M=block(law,1)
    assert equals_scalar(times(S,S),16)
    H=times(M,S)
    assert equals_scalar(times(H,adj(H)),256)
    K=times(times(S,H),S)
    T=times(H,adj(K));den=16*4*16*4
    # T / den in SU(3) since H and K have equal determinants when normalized.
    assert equals_scalar(times(T,adj(T)),den**2)
    s=-1 if law=='minus'else 1
    assert tr(T)==((1+2*s)*den//2,0)
    X=matrix(q.primitive(tuple(q.add(a,q.neg(b))for a,b in zip(flat(T),flat(adj(T))))))
    assert tr(X)==q.O and adj(X)==scale(X,-1)
    generators=[('H',H),('S',S)]
    pivots={}
    basis=[]
    def include(word,A):
        v=q.primitive(flat(A));B=matrix(v)
        assert tr(B)==q.O and adj(B)==scale(B,-1)
        if q.append_rank(pivots,v):basis.append((word,B))
    include('',X)
    for name,V in basis:
        for letter,U in generators:
            include(letter+name,times(times(U,V),adj(U)))
    assert len(basis)==(8 if s==-1 else 3)
    return dict(law=law,S_times_4=S,contact_times_4=M,H_times_16=H,T_den=den,
                T_numer=T,trace_twice=1+2*s,ad_rank=len(basis),pivots=sorted(pivots),
                primitive_basis=basis)
if __name__=='__main__':
    q.check_local()
    print(json.dumps([one(law)for law in ('joint','plus','minus')],separators=(',',':')))
