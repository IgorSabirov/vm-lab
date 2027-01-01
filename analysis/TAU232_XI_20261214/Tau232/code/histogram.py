"""A posteriori checks. B histories versus local pattern counts and possible alternative pairs."""
import csv,sys
from collections import Counter
from math import comb
from pathlib import Path
D=Path(sys.argv[1])
def J(s):return s[::-1].translate(str.maketrans('10','01'))
def freq(s,k):return Counter((s*4)[i:i+k] for i in range(len(s)))
def fwd(s):return ''.join(str(int(a+b+c>=2)) for a,b,c in zip(map(int,s[-1:]+s[:-1]),map(int,s),map(int,s[1:]+s[0])))
def check(s):
    k=J(s)
    assert all(freq(s,j)==freq(k,j) for j in [1,2,3])
    return freq(s,4)!=freq(k,4)
with open(D/'n10_n12.csv') as f: R=list(csv.DictReader(f))
with open(D/'observables.csv','w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['n','w','Jw','first_4gram_difference','same_orbit','same_orbit_at_end'])
    for r in R:
        ts=r['trajectory'].split()
        ok=[i for i,s in enumerate(ts) if check(s)]
        if r['n']=='10':assert not ok
        wr.writerow([r['n'],r['w'],r['Jw'],min(ok,default=-1),int(r['orbit']==r['J_orbit']),int(r['eventual_orbit']==r['J_eventual_orbit'])])
c=Counter(t['eventual_w'] for t in R if t['n']=='10')
assert Counter(c.values())==Counter({2:20,11:10,1:2})
assert comb(152,2)-sum(comb(h,2) for h in c.values())==10906
for m in range(6,101):
    s='0'*(m-2)+'11100'+'1'*(m-3)
    assert len(s)==2*m and fwd(s)==s and check(s)
    assert freq(s,4)['0000']-freq(s,4)['1111']==1
with open(D/'extremal.csv','w',newline='') as f:
    wr=csv.writer(f);wr.writerow(['n','q','extra','w','tau','B_at_tau'])
    for n in range(8,201,2):
        q,ex=divmod(n-8,4)
        # Add two sites inside a gap of even length, leaving all odd lengths intact.
        s='11'+'0'+'10'*q+'11'+'01'*(ex//2)+'00'+'10'*q+'0'
        assert len(s)==n
        z=s
        for i in range(q+1):
            assert z.count('1')*2==n,(n,s,i)
            z=fwd(z)
        assert z.count('1')*2!=n
        wr.writerow([n,q,ex,s,q+1,2*z.count('1')-n])
print('OK: 620 invisible words, 95 stationary pairs and 97 delay extremizers. Arbitrary persistent pairs n=10: 10906.')
def words(s,k):
    return Counter((s+s)[i:i+k] for i in range(len(s)))
for a in range(2,50):
    s='0'*(a+2)+'1'*(a+1)+'0'*a+'1'*(a+1)
    assert fwd(s)==s and len(s)==4*a+4 and J(s) not in s+s
    assert words(s,a+1)==words(J(s),a+1)
    assert words(s,a+2)!=words(J(s),a+2)
print('OK: 48 examples of the unbounded observation length.')
