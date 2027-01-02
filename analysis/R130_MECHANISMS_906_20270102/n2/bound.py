"""Rigorous bounds and exact finite-time evaluation of the length contrast."""
import csv,math,ast,hashlib
from fractions import Fraction as Q
from collections import Counter,defaultdict
from pathlib import Path
from decimal import Decimal as D, getcontext
getcontext().prec=60
root=Path.cwd()
K=10**16
def sqrt_bounds(v):
    assert isinstance(v,Q) and v>=0
    a=math.isqrt(v.numerator*K**2//v.denominator)
    return Q(a,K),Q(a+int(a*a*v.denominator!=v.numerator*K*K),K)
def read():
    for r in csv.DictReader((root/'cert.csv').open()):
        yield [int(r[x]) for x in 'u v weight s m k t0 L0 A B d'.split()]+[ast.literal_eval(r['events']),ast.literal_eval(r['prefix'])]
def cycles():
    per=defaultdict(list)
    for p,i,d in list(csv.reader((root/'periodic.csv').open()))[1:]:
        assert int(i)==len(per[int(p)])
        per[int(p)].append(int(d))
    return per
def length(row,t):
    _,_,_,_,_,_,t0,L,A,B,d,changes,prefix=row
    if t<t0:return 2+sum(c for a,c in prefix if a<=t)
    a=2*A-B
    h=(math.isqrt(a*a+8*B*(t-t0))-a)//(2*B)
    r=t-t0-A*h-B*h*(h-1)//2
    assert h>=0 and 0<=r<A+B*h
    return L+d*h+sum(c for u,v,c in changes if u+v*h<=r)
def exact(t,X,C):
    return sum(g[t%p] for p,g in C.items())+sum(-r[2]*r[3]*length(r,t) for r in X)
def main():
    X=list(read());C=cycles()
    pc=sum(max(abs(x) for x in g) for g in C.values())
    print('periodic bound',pc,'common period',math.lcm(*C))
    W=Counter();Wsec=Counter();hi0,lo0=Q(pc),Q(-pc);cLo=cHi=Q(0)
    for r in X:
        u,v,w,s,m,k,t0,L,A,B,d,changes,pref=r
        Z=Q(2*d*d,B)
        W[Z]-=s*w
        Wsec[s,m,k,Z]+=w
        z1,z2=sqrt_bounds(Z)
        cLo+=min(-s*w*z1,-s*w*z2);cHi+=max(-s*w*z1,-s*w*z2)
        # t_h=t0+Ah+Bh(h-1)/2. h+u0 <= sqrt(2t_h/B) <= h+v0.
        beta=Q(A,B)-Q(1,2)
        assert beta>=0
        lb,ub=sqrt_bounds(Q(2*t0,B))
        u0=min(beta,lb);v0=max(beta,ub)
        cc=[0]
        for j,(a,b,c) in enumerate(changes):
            assert 0<a<=A and 0<=b<=B
            if j:assert a>changes[j-1][0] and b>=changes[j-1][1]
            cc.append(cc[-1]+c)
        assert cc[-1]==d
        Lb=L+min(cc)-d*(1+v0)
        Ub=L+max(cc)-d*u0
        lo0+=min(-s*w*Lb,-s*w*Ub);hi0+=max(-s*w*Lb,-s*w*Ub)
    t0=max(r[6] for r in X)
    # Collect rational multiples of square-free roots without using floating point.
    coeff=Counter()
    for z,weight in W.items():
        n=z.numerator*z.denominator
        sq=max(j for j in range(1,math.isqrt(n)+1) if n%(j*j)==0)
        coeff[n//(sq*sq)]+=weight*Q(sq,z.denominator)
    assert dict(coeff)=={1:Q(1096,3),2:6,3:-128,5:Q(-144,5),6:32,
                         7:Q(48,7),10:Q(-224,5),33:Q(384,11)}
    print('radicals',dict(sorted(coeff.items())))
    with (root/'sectors.csv').open('w',newline='') as fh:
        h=csv.writer(fh);h.writerow(['s','m','k','squared_coefficient','weight'])
        for key,w in sorted(Wsec.items()):h.writerow([*key,w])
    for m in [1,2]:
        for k in [1,2]:
            print('class',m,k,'weighted minus, plus',*[sum(math.sqrt(z)*w for (sig,i,j,z),w in Wsec.items() if (i,j,sig)==(m,k,s)) for s in (-1,1)])
    print('cLo cHi (exact, numerator units)',cLo,cHi)
    print('cLo cHi (per initial site)',*[D(c.numerator)/D(131072*c.denominator) for c in (cLo,cHi)])
    print('min_t',t0,'error bounds',lo0,hi0,'per site',float(lo0/131072),float(hi0/131072))
    assert cLo>0
    tmax=max(t0,math.floor((lo0/cLo)**2)+1)
    print('positive for all t>=',tmax)
    assert cLo*cLo*tmax>lo0*lo0 and tmax<=8192
    assert pc==2130 and t0==359 and tmax==1065
    assert lo0/131072>Q(-60518,10**6) and hi0/131072<Q(58979,10**6)
    assert Q(18547877544073999,10**19)<cLo/131072<cHi/131072<Q(18547877544074009,10**19)
    assert exact(0,X,C)==0
    delta=Counter()
    for r in X:
        _,_,w,s,m,k,t,L,A,B,d,changes,pref=r
        for a,c in pref:delta[a]-=s*w*c
        h=0
        while t<8192:
            for a,b,c in changes:delta[t+a+b*h]-=s*w*c
            t+=A+B*h;h+=1
    val=0
    vals=[]
    for i in range(1,8193):
        val+=delta[i]
        e=val+sum(g[i%p] for p,g in C.items())
        vals.append(e)
        assert e>0 if i>=2 else e==0
        if i<=tmax:assert exact(i,X,C)==e
    # SHA-256 of LongG906 cum_gap_G for t=1..8192, integers in ASCII, each followed by LF.
    out=''.join(f'{v}\n' for v in vals).encode('ascii')
    (root/'cum_gap_G.txt').write_bytes(out)
    assert hashlib.sha256(out).hexdigest()=='7359e6d26c7f4e855de20e6830867d65c588266d34eb04fd410b4b20cdfa9459'
    assert min((v,t) for t,v in enumerate(vals[1:],2))==(116,28)
    print('8192 numerators match historical SHA-256. min for 2..8192: 116 at t=28')
    with (root/'values.csv').open('w',newline='') as f:
        fw=csv.writer(f);fw.writerow(['t','numerator','B_denominator','delta_numerator','B_over_sqrt_t'])
        for i in [1,2,3,6,14,28,128,256,512,1024,4096,8192]+[10**j for j in [5,6,8,10,12,16,24,50,100]]:
            a=exact(i,X,C)
            fw.writerow([i,a,131072,a-exact(i-1,X,C),str(D(a)/131072/D(i).sqrt())[:24]])
if __name__=='__main__':main()
