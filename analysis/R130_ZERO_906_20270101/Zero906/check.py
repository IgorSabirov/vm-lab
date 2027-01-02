"""Audit an empty current layer. No alteration of the two supplied solvers."""
from pathlib import Path
import itertools, csv, sys, json
from collections import Counter
import hybrid as h, crystal, Hybrid_906 as g
if not __debug__: raise RuntimeError("Enable assertions")
out=Path(sys.argv[1])
def cyclic(p):return min(p[j:]+p[:j] for j in range(len(p)))
def decode(x):
    # Reconstruct the two rails before transport and reverse the parallel splice.
    t=''.join(str((int(z)&2)|(int(x[i-1])&1)) for i,z in enumerate(x))
    if t[-1]+t[0]=='12':t=t[-1]+t[:-1]
    return t.replace('12','X').replace('3','12').replace('X','3')
def checkvac(n,op):
    start=g.named([0]*n)
    z=start
    for j in range(1,2*n+1):
        z=op(z)
        assert not any(g.word(z)) and len(z)==n
        assert (z==start)==(j==2*n) and g.equal(start,z)==(j%2==0)
        if j==2:assert z==start[1:]+start[:1]
def native(H,z):
    # Inspect the actual outgoing word before the amplitude sum.
    (nn,bb,ww),event=h.forward_structure(H,*z)
    [(b,amp)]=list(h.colour(bb,'minus',1))
    assert amp==1 and not crystal.active(b)[1]
    b2,hist=crystal.gate(b,1,(),1024)
    assert hist==(0,) and b2==b and not any(ww)
    assert sum(bool(v&64) for v in b2)==1 and all(v&5 for v in b2 if v&64)
    assert all(v&3==0 for v in b2)
    return ''.join(str((v>>2)&3) for v in b2), event[1:3]
def audit():
    for n in range(1,129):
        for op in (g.step,g.undo):checkvac(n,op)
    print("Empty named rings passed",flush=True)
    total=Counter()
    with (out/'words.csv').open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(['p','x_next_G','p_decoded','x_next_marked','S','J'])
        for n in range(1,9):
            cnt=Counter()
            for letters in itertools.product('0123',repeat=n):
                p=''.join(letters)
                a=g.named(tuple(map(int,p)))
                b=g.step(a)
                assert g.equal(g.undo(b),a) and all(t&3==0 for t in g.word(b))
                x=''.join(str(t>>2) for t in g.word(b))
                d=decode(x)
                assert cyclic(d)==cyclic(p)
                assert (not x.strip('0'))==(not p.strip('0'))
                cnt['all']+=1
                H=h.Space(p)
                try:z=H.init(0,'0'*n)
                except StopIteration:
                    assert not set(p)&set('13')
                    cnt['without_A']+=1
                    writer.writerow([p,x,d,'NA','',''])
                    continue
                assert set(p)&set('13')
                x2,(s,j)=native(H,z)
                assert cyclic(x2)==cyclic(x)
                rows=list(h.propagate(H,z,1,'minus',1024,N=1,audit=True))
                assert len(rows)==2
                for r in rows:
                    assert (r[2],r[3],r[5],r[6],r[10],r[12])==(1,1,s,j,len(x),0)
                cnt['marked']+=1
                writer.writerow([p,x,d,x2,s,j])
            assert cnt['all']==4**n and cnt['without_A']==2**n and cnt['marked']==4**n-2**n
            total+=cnt
            print(n,dict(cnt),flush=True)
    assert total==Counter(all=87380,without_A=510,marked=86870)
    for n in range(1,129):
        try:crystal.active(bytes(n))
        except StopIteration:pass
        else:raise AssertionError(n)
    cases={}
    for p in ['3000','1200','1020','1002','1000','2000','0000']:
        a=g.named(tuple(map(int,p)))
        cases[p]={'G':g.hx(g.step(a)), 'inverse_G':g.hx(g.undo(a))}
        H=h.Space(p)
        if H.flux[0]:
            z=H.init(0,'0000')
            for sign in [1,-1]:
                r=list(h.propagate(H,z,sign,'minus',1024,N=1,audit=True))[1]
                cases[p]['hybrid'+str(sign)]=dict(basis=r[2],mean_S=r[5],mean_J=r[6],mean_N=r[10])
    data={'total':dict(total),'vacuum_steps_per_sign':sum(2*n for n in range(1,129)),'examples':cases}
    (out/'summary.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':audit()
