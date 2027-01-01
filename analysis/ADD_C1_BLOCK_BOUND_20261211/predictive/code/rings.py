"""Independent bit-set simulator. Bit 0 is the leftmost site in the written word."""
from pathlib import Path
from math import gcd
from collections import Counter
import gzip, csv, json, sys
src=Path(__file__).resolve().parents[1]/'inputs/R130'

def state(w):
    return len(w),sum((int(x)&1)<<i for i,x in enumerate(w)),sum((int(x)>>1)<<i for i,x in enumerate(w))
def merges(s):
    L,a,b=s
    y=b&~a
    return (a&~b)&((y>>1)|((y&1)<<(L-1)))
def step(s):
    L,a,b=s
    m=merges(s)
    if m:
        if m>>(L-1):
            a=((a<<1)&((1<<L)-1))|(a>>(L-1))
            b=((b<<1)&((1<<L)-1))|(b>>(L-1))
            m<<=1
            m=(m&((1<<L)-1))|1
    # Rewrite from the most significant end; lower input indices do not change.
    d=a&b
    while d or m:
        k=(d|m).bit_length()-1
        one=1<<k
        if d&one:
            a=(a&(2*one-1))|((a&-int(2*one))<<1)
            b=(b&(one-1))|((b&-one)<<1)
            L+=1; d^=one
        else:
            a=(a&(2*one-1))|((a&-(4*one))>>1)
            b=(b&(one-1))|((b&-(2*one))>>1)
            L-=1; m^=one
    return L,(a>>1)|((a&1)<<(L-1)),b
def evts(w,howmany):
    s=state(w); out=[]; t=0
    # Skip exactly the empty steps by rotating A to the first possible coincidence.
    while len(out)<howmany:
        L,a,b=s
        assert not merges(s)
        if not a&b:
            d=L
            mask=a|(a<<L)
            x=b
            while x:
                j=(x&-x).bit_length()-1
                y=mask>>j; d=min(d,(y&-y).bit_length()-1)
                x&=x-1
            t+=d
            a=(a>>d)|((a&((1<<d)-1))<<(L-d))
            s=L,a,b
        assert a&b and not merges(s)
        out.extend([t]*(a&b).bit_count())
        t+=1
        s=step(s)
    return out
def necklaces(n):
    # Fredricksen-Kessler-Maiorana generation via periodic prefixes.
    a=[0]*(n+1)
    def gen(t,r):
        if t>n:
            if n%r==0:yield ''.join(map(str,a[1:])),r
            return
        a[t]=a[t-r]
        yield from gen(t+1,r)
        for i in range(a[t-r]+1,4):
            a[t]=i
            yield from gen(t+1,t)
    yield from gen(1,1)
def phi(n):return sum(gcd(i,n)==1 for i in range(1,n+1))
def count(n):
    z=[2,4]
    for _ in range(2,n+1):z.append(4*z[-1]-z[-2])
    labelled=lambda d:z[d]-2**(d+1)+1
    u=sum(phi(n//d)*labelled(d) for d in range(1,n+1) if n%d==0)
    assert u%n==0
    return z[n],labelled(n),u//n
def Tmin(w):
    # Largest first arrival from the complementary gaps, not a particle simulation.
    tokens=[(j,c) for j,x in enumerate(w) for c in ('','a','b','ba')[int(x)]]
    N=len(tokens); best=0
    for i,(a,k) in enumerate(tokens):
        b,k2=tokens[(i+1)%N]
        if k!='a' or k2!='b':continue
        if a==b:
            assert N==2
            continue
        items=''.join(tokens[j%N][1] for j in range(i+2,i+N))
        idx=[j for j,c in enumerate(items) if c=='a']
        cost=sum(idx)-len(idx)*(len(idx)-1)//2
        best=max(best,len(w)-(b-a)%len(w)+cost)
    return best
def verify(out):
    ref={r['word']:r for r in csv.DictReader((src/'classes.csv').open())}
    totals=Counter();total=0
    with (out/'burnside.csv').open('w') as g,(out/'small.csv').open('w') as h,(out/'recount.csv').open('w') as u:
        csvw=csv.writer(g); tiny=csv.writer(h);raw=csv.writer(u)
        csvw.writerow('L trace both labelled_covered Burnside FKM cumulative saturated zero_margin'.split())
        tiny.writerow('word p q L first_max splits_in_window endpoint_splits gain'.split())
        raw.writerow('word orbit p q max_first measured_gain saturation'.split())
        for n in range(1,11):
            z,both,nb=count(n); c=cnt=sat=eq=0
            for w,per in necklaces(n):
                s=state(w)
                if not s[1] or not s[2] or merges(s):continue
                p,q=s[1].bit_count(),s[2].bit_count()
                c+=1;cnt+=per;tm=Tmin(w)
                if n<=9:
                    r=ref.pop(w)
                    assert (per,p,q,tm)==tuple(int(r[k]) for k in ('orbit','p','q','max_first'))
                measure=[]
                for _ in range(n):
                    measure.append((s[1]&s[2]).bit_count())
                    s=step(s)
                    assert not merges(s)
                g0=s[0]-n
                assert g0==sum(measure)
                assert (g0==p*q)==(tm<n),(w,tm,n,g0)
                if n<=9:assert g0==int(r['gain'])==int(r['expected_gain'])
                if p==q==2:assert g0==4
                if n<=6 and p<=3 and q<=3:
                    tiny.writerow([w,p,q,n,tm,' '.join(map(str,measure)),(s[1]&s[2]).bit_count(),g0])
                if n<=9 and p==q==2:totals['22_classes']+=1
                if n<=9 and min(p,q)==1:totals['unit_classes']+=1
                sat+=int(g0==p*q);eq+=int(tm==n)
                raw.writerow([w,per,p,q,tm,g0,int(g0==p*q)])
            assert c==nb and cnt==both
            total+=c
            csvw.writerow([n,z,both,cnt,nb,c,total,sat,eq])
            if n in (8,9,10):totals['cum'+str(n)]=total
    assert not ref
    return totals
def curves(out):
    tot=Counter()
    with (out/'curves.csv').open('w') as f,(out/'curve_rows.csv').open('w') as g:
        w=csv.writer(f);rows=csv.writer(g)
        w.writerow('seed first_merge_counts m size_m length_points future_points final_L'.split())
        rows.writerow('seed t ref_L L ref_merges merges ref_splits splits'.split())
        for seed in range(202611170,202611174):
            root=str(src/f'uniform_{seed}_forward')
            s=state(json.loads(gzip.decompress(Path(root+'_words.json.gz').read_bytes()))['initial'])
            data=list(csv.DictReader(gzip.open(root+'.csv.gz','rt')))
            ms=[];m=None
            assert len(data)==4097
            for t,r in enumerate(data):
                L,a,b=s
                mv=merges(s).bit_count()
                if not mv and m is None:m=t;Lm=L
                if m is not None:assert mv==0
                if t<6:ms.append(mv)
                assert (int(r['t']),int(r['L']),int(r['n_f']),int(r['na']),int(r['nb']))==(t,L,mv,a.bit_count(),b.bit_count())
                hits=(a&b).bit_count()
                if t<4096:
                    assert hits==int(r['split_next']) and mv==int(r['merge_next'])
                    s=step(s)
                rows.writerow([seed,t,r['L'],L,r['n_f'],mv,r['split_next'] if t<4096 else '',hits if t<4096 else ''])
            w.writerow([seed,' '.join(map(str,ms)),m,Lm,len(data)-m,len(data)-m-1,L])
            tot['all_rows']+=len(data);tot['from_m']+=len(data)-m;tot['future']+=len(data)-m-1
    return tot
if __name__=='__main__':
    out=Path(sys.argv[1])
    print(verify(out));print(curves(out))
