"""Exact named-state probe for the 16 four-letter motifs. Run python3 -B color.py.
The unmodified local-law donor lives in law.py. No BBN coupling is assumed here.
"""
import csv, json, hashlib, itertools, sys, gzip, io
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
from law import Ring, S, C, gate, check_local, norm, dot, mul, add, conj, O, E, rot, counts

LAWS=('S','G','solo','minus','plus')
HORIZON=8
ROOT=Path(__file__).resolve().parent

@lru_cache(None)
def local(m,law,d):
    """Both-leg amplitude in units of 1/4, d = +1 or -1."""
    if law=='S' or not (m&5 and m&10):
        return ((S(m),(4,0)),)
    if law=='solo':
        # Forward W_- C^{-1} S.  Its adjoint is S C W_-^dagger.
        if d==1: return gate(C(S(m),-1),'minus',1)
        return tuple((S(C(y,1)),a) for y,a in gate(m,'minus',-1))
    return gate(m,law,d)

def tests_local():
    check_local()
    for law in LAWS:
        for d in [1,-1]:
            for m in range(16):
                row=dict(local(m,law,d))
                assert len(row)==len(local(m,law,d))
                for k in range(16):
                    assert row.get(k,O)==conj(dict(local(k,law,-d)).get(m,O))
                    col=dict(local(k,law,d))
                    assert dot([conj(v) for v in row.values()],[col.get(j,O) for j in row])==((16,0) if m==k else O)
                if law=='minus':
                    assert {y:norm(a) for y,a in local(m,'minus',d)}=={y:norm(a) for y,a in local(m,'plus',d)}
                    if d==1:
                        # U_solo S U_G = U_minus, including single occupancy.
                        assert local(S(local(m,'G',1)[0][0]),'solo',1)==local(m,'minus',1)

def edges(r,z,law,d):
    """One tick with integer amplitudes and the explicit pre-I named state."""
    v=r.move(r.geom(z),1) if d==1 else z
    for choice in itertools.product(*(local(m,law,d) for _,m in v)):
        amp=(r.D,0)
        a=[]
        for (u,_),(b,c) in zip(v,choice):
            a.append((u,b))
            if c!=(4,0):
                x,y=mul(amp,c)
                assert x%4==y%4==0
                amp=(x//4,y//4)
        pre=z if d==1 else rot(list(r.move(tuple(a),-1)))
        y=rot(a if d==1 else list(r.geom(pre)))
        yield y,amp,pre

def events(z):
    """Count distinct local splits and mergers, including across the cut."""
    m=tuple(t for _,t in z)
    return (sum(t in (3,12) for t in m),
            sum(pair in ((1,2),(8,4)) for pair in zip(m,m[1:]+m[:1])))

def evolve(r,psi,mixture,law,d,verify=False):
    # Each named basis ray has one outgoing edge per local choice.
    # Dephasing is in the full named basis after every tick.
    amp={}; hist={}; pre_by_y={}
    for z in mixture if mixture is not None else psi:
        paths=list(edges(r,z,law,d))
        if verify:
            assert len(paths)==len({y for y,_,_ in paths})
            assert sum(norm(a) for _,a,_ in paths)==r.D**2
            if law in ('G','plus','minus'):
                assert {y:a for y,a,_ in paths}==dict(r.edges(z,law,d))
        for y,a,pre in paths:
            if z in psi:
                amp[y]=add(amp.get(y,O),mul(a,psi[z]))
            if mixture is not None:
                hist[y]=hist.get(y,0)+norm(a)*mixture[z]
                if d==-1:
                    assert pre_by_y.setdefault(y,pre)==pre
            if verify:
                assert counts(y)==r.flux and len(set(u for u,_ in y))==len(y)
                if d==-1:
                    assert rot(list(r.geom(y)))==pre
    return {y:a for y,a in amp.items() if a!=O},hist,pre_by_y

def measure(psi,hist,den,pre):
    p=h=cancel=split=merge=tv=0
    for z,v in hist.items():
        w=norm(psi.get(z,O))
        s,m=events(pre[z] if pre else z)
        if s+m:
            p+=w
            h+=v
            if s==m: cancel+=w
        split+=s*w
        merge+=m*w
        tv+=abs(v-w)
    return [Fraction(n,den) for n in (p,h,split,merge,cancel)]+[Fraction(tv,2*den)]

def showname(r,u):
    a=r.names[u]
    if a[0]=='atom':return str(a[1])
    if a[0]=='pair':return '('+showname(r,a[1])+','+showname(r,a[2])+')'
    return a[0]+showname(r,a[1])

def run(motif,d,law,dist):
    r=Ring(motif)
    psi={r.start:E};hist={r.start:1};den=1
    rows=[]
    for j in range(HORIZON+1):
        assert sum(norm(a) for a in psi.values())==sum(hist.values())==den**2
        assert set(psi)<=set(hist)
        mean_len=Fraction(sum(len(z)*norm(a) for z,a in psi.items()),den**2)
        if dist is not None:
            for z,n in hist.items():
                k,l=psi.get(z,O)
                state=' '.join(showname(r,u)+'=%X'%m for u,m in z)
                dist.writerow([motif,d,law,j,state,k,l,den,n,den**2])
        nxt,h2,pre=evolve(r,psi,hist,law,d,True)
        assert sum(norm(a) for a in nxt.values())==sum(h2.values())==(den*r.D)**2
        # For d=-1 all paths reaching the same y have a unique pre-I state,
        # since I is a permutation. Interference must be included before counting.
        obs=measure(psi,hist,den**2,None) if d==1 else measure(nxt,h2,(den*r.D)**2,pre)
        assert 0<=obs[0]<=1 and 0<=obs[1]<=1 and 0<=obs[4]<=obs[0] and 0<=obs[5]<=1
        assert Fraction(sum(len(z)*norm(a) for z,a in nxt.items()),(den*r.D)**2)-mean_len==obs[2]-obs[3]
        if law in ('S','G'):
            assert obs[0]==obs[1] and obs[5]==0 and len(psi)==len(hist)==1
        rows.append([motif,d,law,j,*obs,mean_len,len(psi),len(hist)])
        psi,hist,den=nxt,h2,den*r.D
    # Full unmeasured round trip, including the last probe tick.
    for j in range(HORIZON+1):
        psi,_,_=evolve(r,psi,None,law,-d)
        den*=r.D
        assert sum(norm(a) for a in psi.values())==den**2
    assert psi=={r.start:(den,0)}
    return rows

def main():
    if not __debug__:raise RuntimeError('Tests require assertions')
    tests_local()
    out=ROOT/'out'
    out.mkdir(exist_ok=True)
    dist=None
    if '--states' in sys.argv:
        stream=io.TextIOWrapper(gzip.GzipFile(filename=str(out/'states.csv.gz'),mode='wb',mtime=0),encoding='utf-8',newline='')
        dist=csv.writer(stream,lineterminator='\n')
        dist.writerow('motif sign law j state amp_re amp_im amp_den dephased_num dephased_den'.split())
    rows=[]
    for m in itertools.product('12',repeat=4):
        for d in [1,-1]:
            res={law:run(''.join(m),d,law,dist) for law in LAWS}
            for j in range(HORIZON+1):
                assert res['minus'][j][5]==res['plus'][j][5]
            for r in res.values():rows.extend(r)
    if dist is not None:stream.close()
    with (out/'color.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('motif sign law j p p_dephased mean_splits mean_merges p_active_zero_net tv_dephasing mean_len n_states n_dephased'.split())
        w.writerows(rows)
    lookup={tuple(row[:4]):row for row in rows}
    assert len(lookup)==len(rows)==16*2*len(LAWS)*(HORIZON+1)
    stats={}
    for d in [1,-1]:
        g=[row for row in rows if row[1]==d and row[2]=='minus']
        phase=[row for row in g if row[4]!=lookup[row[0],d,'plus',row[3]][4]]
        deco=[row for row in g if row[4]!=row[5]]
        stats[str(d)]=dict(cases_minus=len(g),changed_vs_plus=len(phase),changed_vs_dephased=len(deco),
                           first_j_vs_plus=min((row[3] for row in phase),default=None),
                           first_j_vs_dephased=min((row[3] for row in deco),default=None))
    audit=dict(rows=len(rows),roundtrips=16*2*len(LAWS),ticks_each_direction=HORIZON+1,
               max_support=max(row[-2] for row in rows),max_dephased=max(row[-1] for row in rows),
               active_zero_net_rows=sum(bool(row[8]) for row in rows),signs=stats,
               donor_sha256=hashlib.sha256((ROOT/'law.py').read_bytes()).hexdigest(),
               csv_sha256=hashlib.sha256((out/'color.csv').read_bytes()).hexdigest())
    (out/'verification.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))

if __name__=='__main__':main()
