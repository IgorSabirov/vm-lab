"""Lemma 4. Integer arithmetic over Z[i] with common denominators."""
import json
from itertools import product
import law as L, density as d, program
from law import E,O,mul,add,norm
from density import matrix, times, scale, flat, adj
if not __debug__: raise RuntimeError("Please enable assertions.")
A=(1,4,5)
I=range(3)
def scalar(z,X):
    return matrix([mul(z,v) for v in flat(X)])
def plus(X,Y):
    return matrix([add(a,b) for a,b in zip(flat(X),flat(Y))])
def reduced(X,k):
    def exact(z):
        assert all(v%k==0 for v in z)
        return tuple(v//k for v in z)
    return matrix(list(map(exact,flat(X))))
def block(law,bi,bo):
    m=[O]*9
    for j,a in enumerate(A):
        for mask,z in L.gate(a+2*A[bi-1],law,1):
            if mask&10==2*A[bo-1]: m[3*A.index(mask&5)+j]=z
    return matrix(m) # denominator 4
def P(j):return matrix([E if a==b==j else O for a,b in product(I,I)])
def check_local():
    results={}
    for law in ('plus','joint','minus'):
        M=block(law,1,2)
        K=block(law,3,3)
        assert M==d.block(law,1)
        cert=d.one(law)
        if law!='joint':
            s=1 if law=='plus' else -1
            assert scale(K,2)==scalar((s,s),M)
            assert d.equals_scalar(times(adj(K),K),8)
        else:
            assert K==scalar((2,2),reduced(d.block('joint',0),4))
        results[law]=dict(M_times4=M,K_times4=K,rank_for_S_M=cert['ad_rank'],trace_T_twice=cert['trace_twice'],word_basis=[w for w,_ in cert['primitive_basis']])
    return results
M=reduced(block('minus',1,2),2) # 2 M
S=reduced(d.block('minus',0),4) # S
# Recorded conditional maps have denominator 8.
regular=scalar((0,1),times(M,M))
extra=scalar((0,1),times(times(M,times(S,P(0))),M))
def loop(n, stop=False):
    r=L.Ring('1'+'0'*(n-2)+'A')
    states={}
    for j,a in enumerate(A):
        z=((0,a),)+r.start[1:]
        states[z]=tuple(E if i==j else O for i in I)
    rows=[]
    for t in range(1,n+3):
        nxt={}
        for z,vec in states.items():
            for y,v in r.edges(z,'minus',1):
                if stop and t==1 and not any((m&10)==10 for u,m in y):continue
                nxt[y]=tuple(add(x,mul(u,v)) for x,u in zip(nxt.get(y,(O,)*3),vec))
        states={z:v for z,v in nxt.items() if any(w!=O for w in v)}
        assert all(sum(norm(vec[j]) for vec in states.values())==16**t//(2 if stop else 1) for j in I)
        if t<n+1:continue
        env={}
        for z,v in states.items():
            if not any((m&10)==10 for u,m in z):continue
            out,=[A.index(m&5) for u,m in z if m&5]
            label=tuple((u,m&10,bool(m&5)) for u,m in z)
            env.setdefault(label,[(O,)*3]*3)[out]=v
        Ks={len(label):reduced(tuple(X),4**t//8) for label,X in env.items()}
        assert len(Ks)==len(env)
        if n%2==0:
            base=scalar((0,1),times(times(M,S),M)) if stop else extra
            expected={n:base if t==n+1 else times(S,base)}
        elif t==n+1: expected={n:regular}
        else:
            expected={n:times(S,regular)}
            if not stop:expected[n+2]=scale(extra,-1)
        assert Ks==expected,(t,n,Ks,expected)
        effect=scale(M,0)
        for X in Ks.values():effect=plus(effect,times(adj(X),X))
        rows.append(dict(n=n,t=t,first_filter=stop,K_times8_by_length=Ks,E_times8=reduced(effect,8)))
    return rows
L.check_local()
words=[program.simulate(''.join(w)) for t in range(1,7) for w in product('SW',repeat=t)]
report=dict(local=check_local(),word_count=len(words),loops=[row for n in range(3,33) for stop in (False,True) for row in loop(n,stop)])
print(json.dumps(report,separators=(',',':'),sort_keys=True))
