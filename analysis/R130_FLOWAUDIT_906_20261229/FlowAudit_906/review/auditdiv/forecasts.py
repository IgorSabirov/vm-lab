"""Check the prior fixed-prefix predictions against every future event on each certified tail."""
import sys,csv,json
from math import gcd
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from proof import cal_at,base
def solve(l,r):
    ch=r['channel'];n=int(r['prefix'])
    start=l['pre'+ch];ev=l[ch];m=len(ev);L=len(start)
    if not m:
        assert not r['lag'] and ch=='T' and not r['times_exact'] and L<n
        return 'finite'
    cal=cal_at(l['anchor'],l['b'],l['d'],ev)
    def u(i):return start[i][0] if i<L else cal(i-L)
    assert r['times_exact']=='1'
    lag,D,a=(int(r[z]) for z in ['lag','D','gcd'])
    assert lag<=n//8
    def match(i,q,qd):
        return u(i+2*q)-2*u(i+q)+u(i)==qd
    # Reconstruct the finite-interval choice and check every later index.
    for q in range(1,lag):
        d=u(n-1)-2*u(n-1-q)+u(n-1-2*q)
        if d<0:continue
        if not all(match(i,q,d) for i in range(n//2,n-2*q)):continue
        assert min(u(i+1+q)-u(i+q)-u(i+1)+u(i) for i in range(n-2*q-1,n-q-1))<0
    assert all(match(i,lag,D)for i in range(n//2,max(n,L)+2*m))
    slopes=[u(i+1+lag)-u(i+lag)-u(i+1)+u(i) for i in range(n-2*lag-1,n-lag-1)]
    assert min(slopes)>=0 and sum(slopes)==D and gcd(*slopes)==a
    assert (F(a*a,D) if D else F(0))==F(r['k_gcd']) and F(D,lag*lag)==F(r['k_index'])
    return 'forever'
def check(dest):
    data={}
    for l in map(json.loads,(dest/'calendars.jsonl').open()):
        data[tuple(map(str,l['key']))]=l
    from itertools import product
    def canon(w):
        return min(w[j:]+w[:j]for j in range(len(w)))
    full={canon(''.join(w))for n in range(1,5)for w in product('0123',repeat=n) if set('13')&set(w) and set('23')&set(w)}
    for sign in ('1','-1'):
        pool={canon(k[1]):a['g']for k,a in data.items()if len(k[1])<=4 and set(k[1])<=set('0123') and k[2]==sign}
        assert set(pool)==full and len(pool)==82 and list(pool.values()).count(0)==11
        low={w:g for w,g in pool.items()if '12' not in w*2}
        assert len(low)==61 and {w for w in low if low[w]==0}=={'0003','0103','0203','021','03','0303'}
    seen=set();counts=Counter()
    for r in csv.DictReader((base/'selected.csv').open()):
        k=tuple(r[t]for t in ['cohort','word','sign','A','B'])
        ch=r['channel']
        assert (k,ch)not in seen
        seen.add((k,ch))
        result=solve(data[k],r)
        counts[ch,result]+=1
    assert len(seen)==2196 and len(data)==1098
    print('Exact infinite forecast checks',counts)
    assert counts==Counter({('T','forever'):1041,('T','finite'):57,('E','forever'):1098})
    for k,v in data.items():
        if k[1]in ('906'*4,'906'*8) and k[-2:]==('0','6'):
            assert v['preT']==[[17,0,'E']] and v['T']==[[21,4,'E']]
            assert [v[t] for t in ['anchor','b','d']]==[62,78,16]
            if len(k[1])==12:
                assert v['preE']==[[17,0,'E'],[52,0,'12']] and v['E']==[[21,4,'E'],[64,12,'12']]
            else:
                assert v['preE']==v['preT'] and v['E']==v['T']
        if k==('extra','132','-1','1','0'):
            assert v['preT']==[[2,0,'3'],[3,0,'C'],[13,0,'3'],[14,0,'C'],[28,0,'3'],[29,0,'C']]
            assert v['T']==[[17,2,'3'],[18,2,'C']]
            assert [v[t] for t in ['anchor','b','d']]==[30,21,4]
            assert v['preE']==[[3,0,'C'],[8,0,'12'],[14,0,'C'],[21,0,'12'],[29,0,'C']]
            assert v['E']==[[8,0,'12'],[18,2,'C']]
if __name__=='__main__':check(Path(sys.argv[1]) if len(sys.argv)>1 else base/'out')
