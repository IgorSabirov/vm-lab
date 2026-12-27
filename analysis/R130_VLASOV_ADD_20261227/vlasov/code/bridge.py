"""Exact check of a block encoding of the restricted family, with both time directions."""
import sys, json
from pathlib import Path
from itertools import product
from test import save, next_pair, basis, hexword, out
import gas,rule
def encode(A,B):
    # Previous layer, current layer. Left-moving 231 and right-moving 132.
    n=len(A); p=set();x=set()
    for y,profile,s in [(0,A,-1),(3,B,1)]:
        for i,occ in enumerate(profile):
            if occ:
                for j in [0,1]:
                    p.add(((2*i+j*s)%(2*n),y))
                    x.add(((2*i+(j+1)*s)%(2*n),y))
    return p,x
def decode_pair(v,t,n):
    p,x=v
    return tuple(tuple(int(((2*i+t)%(2*n),y) in p-x) for i in range(n)) for y in (0,3))
def mask(A,B):
    # By coordinates, reimplemented without gas.encode.
    n=len(A); w=[]
    for i in range(n):
        a,b=not A[i],not B[i]
        c=not a and (not b or B[(i+1)%n])
        d=not b and (not a or A[i-1])
        w.append(int(a)+2*b+4*c+8*d)
    return tuple(w)
def shift(v,t,n):
    return tuple({((i-t)%(2*n),y) for i,y in z} for z in v)
def run():
    assert __debug__
    gas.testlocal();rule.test_local()
    fixed=0
    table=[['N','profiles','pairs','forward','backward','active_site_updates_forward']]
    for n in range(3,13):
        codes=[a for a in product((0,1),repeat=n) if gas.gap(a)]
        tallies=[0,0];active=0
        for A,B in product(codes,repeat=2):
            v=encode(A,B)
            assert decode_pair(v,0,n)==(A,B)
            w=mask(A,B)
            assert w==gas.encode(A,B)
            active+=sum(gas.E(w))
            for index,t in enumerate((1,-1)):
                u=next_pair(*v,2*n) if t==1 else next_pair(*v[::-1],2*n)[::-1]
                a,b=decode_pair(u,t,n)
                assert (a,b)==(A[t:]+A[:t],B)
                assert shift(u,t,n)==encode(a,b)
                assert mask(a,b)==rule.step(w,t)
                # Compare two Vlasov ticks in the fixed frame, for both t=1,-1.
                v2=next_pair(*u,2*n) if t==1 else next_pair(*u[::-1],2*n)[::-1]
                au,bu=decode_pair(v2,0,n)
                assert (au,bu)==(A[t:]+A[:t], B[-t:]+B[:-t])
                assert v2==encode(au,bu)
                q2=rule.step(rule.step(w,t),t)
                assert mask(au,bu)==q2[-t:]+q2[:-t]
                fixed+=1
                tallies[index]+=1
        table.append((n,len(codes),len(codes)**2,*tallies,active))
    save('bridge.csv',table)
    print('fixed-frame directional checks:',fixed)
    print('profile pairs:',sum(t[2] for t in table[1:]))
    print('nontrivial D updates:',sum(t[-1] for t in table[1:]))
    # One example, trace in the stationary grid read through the moving detector.
    n=12
    A=tuple(int(i in (1,5,9)) for i in range(n))
    B=tuple(int(i in (2,5,10)) for i in range(n))
    w=mask(A,B);v=encode(A,B)
    lines=[['t','A','B','QD','read_V','number_of_changed_sites_D','vrow0','vrow3']]
    for t in range(2*n+1):
        a,b=decode_pair(v,t,n)
        def row(y):return ''.join(str(int((j,y) in v[0])+2*int((j,y) in v[1])) for j in range(2*n))
        assert mask(a,b)==w
        lines.append([t,hexword(a),hexword(b),hexword(w),hexword(mask(a,b)),sum(gas.E(w)),row(0),row(3)])
        w=rule.step(w,1);v=next_pair(*v,2*n)
    save('bridge_trace.csv',lines)
    for name,alphabet in [('QD16',list(range(16))),('QD9',[0,1,2,3,4,6,8,9,12])]:
        rows=set()
        for w in product(alphabet,repeat=3):
            v=rule.step(w,1)
            assert set(v)<=set(alphabet) and rule.step(v,-1)==w
            def energy(z):
                return (sum((i&3).bit_count() for i in z),sum((i&5)==5 for i in z)+sum((i&10)==10 for i in z))
            assert energy(v)==energy(w)
            rows.add(tuple(v.count(j)-w.count(j) for j in alphabet[1:]))
        b=basis(sorted(rows));save(name+'_basis.csv',b)
        print(name,len(alphabet)**3,'rank',len(b),'dimension',len(alphabet)-1-len(b))
        assert len(b)==(13 if name=='QD16' else 7)
    w=(9,0,6)
    print('QD:',hexword(w),hexword(rule.step(w,1)),hexword(rule.step(rule.step(w,1),1)))
if __name__=='__main__':run()
