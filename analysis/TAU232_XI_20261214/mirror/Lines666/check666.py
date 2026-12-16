"""Запуск без сторонних пакетов. python3 check666.py "Вакуум два.txt"
Можно добавить вторым аргументом имя нового каталога для записи CSV."""
import csv, hashlib, json, sys
from pathlib import Path
from collections import Counter
from fractions import Fraction
from itertools import product

if not __debug__:raise SystemExit("Запустите Python без флага -O")
base=Path(__file__).resolve().parent/'inputs'
p=Path(sys.argv[1]) if len(sys.argv)>1 else base/'Вакуум два.txt'
out=Path(sys.argv[2]) if len(sys.argv)>2 else None
if out:out.mkdir(exist_ok=False,parents=True)
def save(name,rows):
    if out:
        with (out/name).open('w',newline='',encoding='utf8') as f:csv.writer(f).writerows(rows)
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
b=p.read_bytes();s=b.decode('utf8')
print('bytes',len(b),'SHA256',hashlib.sha256(b).hexdigest(),'Git blob',blob(b))
original=blob(b)=='df487c86e2e096a63db1231b97518989187473d2'
if not original: print('Внимание. Переданная копия отличается от Git. Для сверки используются фактические номера копии.')
lf=s.split('\n'); uni=s.splitlines()
print('LF',s.count('\n'),'U+2028',s.count('\u2028'),'splitlines',len(uni))
rows=[['LF','splitlines','prior_U2028','offset_bytes_0','line_prefix']]
for q,expected in [('9. Последняя отдельная линия',407),('5. Палиндромная зеркальность',1493),(r'\[ J=\kappa R,',1502),(r'\[ J^2=I',1505),(r'\[ \kappa^2=I,',1507),(r'\[ \boxed{J(w)=w}',1509),('6. Reverse-complement и Rule 232',1522),(r'\[ \boxed{ J(w)=\operatorname{reverse',1525),(r'\[ \boxed{ \tau_{\rm pair}',1540),('9.2. Арифметическое зеркало Галуа',1632)]:
    j=s.find(q)
    if j<0:
        if original:raise ValueError(q)
        continue
    a=s[:j].count('\n')+1;extra=s[:j].count('\u2028')
    u=next(i for i,y in enumerate(uni,1) if q in y)
    if original:assert a==expected and u==a+extra and q in lf[a-1]
    print(a,u,extra,q)
    rows.append([a,u,extra,len(s[:j].encode()),q])
save('lines.csv',rows)
if original:
    assert hashlib.sha256(b).hexdigest()=='e9463e07a1e98030d9c1d9ba7a9c06d80f3bc71ac049ad68326520a3b1dbee29'
    assert (len(b),s.count('\n'),s.count('\u2028'),len(uni))==(268802,3943,382,4325)
    if (base/'reader_1645-1665.txt').exists():
        assert '\n'.join(uni[1644:1665])==(base/'reader_1645-1665.txt').read_text(encoding='utf8')
        print('Весь фрагмент 1645–1665 совпал со splitlines().')
for q in ('666','645','1010011010','1010000101'):
    print(q,s.count(q),[i for i,r in enumerate(lf,1) if q in r])
if (base/'index.json').exists():
    x=(base/'index.json').read_bytes();assert blob(x)=='28a1ce470375328a660d52506fa057f290d802d9'
    h=next(o for o in json.loads(x) if o['id']=='H-MIRROR')
    print(h['statement'],h['status'])
def J(x):return x[::-1].translate(str.maketrans('10','01'))
def F(x):
    ring=x[-1]+x+x[0]
    return ''.join(str((232 >> int(ring[i:i+3],2)) & 1) for i in range(len(x)))
def B(x):return 2*x.count('1')-len(x)
def step(n):
    left=((n<<1)&1023)|(n>>9)
    right=(n>>1)|((n&1)<<9)
    return (left&right)|(n&left)|(n&right)
def run(x):
    tr=[]
    while x not in tr:
        tr.append(x);x=F(x)
    return tr,tr.index(x),next((i for i,y in enumerate(tr) if B(y)!=0),'inf')
C=Counter();counts=[['word','J','fixed_by_J','F232','majority','difference','tau','preperiod','period']]
for z in product('01',repeat=10):
    x=''.join(z);n=int(x,2);a=F(x);m=step(n)
    assert int(a,2)==m and F(J(x))==J(a) and B(J(x))==-B(x)
    pairs=Counter(zip(x,x[1:]+x[0]))
    W=sum(r!=s for r,s in zip(x,x[1:]+x[0]))
    counts_by_type=tuple(pairs[tuple(q)] for q in ('00','01','10','11'))
    assert tuple(2*h for h in counts_by_type)==(10-W-B(x),W,W,10-W+B(x))
    if n==666:assert counts_by_type==(1,4,4,1) and W==8
    tr,pre,tau=run(x)
    if J(x)==x:assert tau=='inf' and all(J(t)==t for t in tr)
    C[tau]+=1;counts.append([x,J(x),int(x==J(x)),a,format(m,'010b'),int(a,2)-m,tau,pre,len(tr)-pre])
save('rule232.csv',counts)
print('tau among all words',C)
assert C=={0:772,1:100,'inf':152}
for x in ['1010011010','0000110111']:
    tr,pre,tau=run(x);print(x,tr,'B',[B(t) for t in tr],'tau',tau,'period',len(tr)-pre)
assert run('0000110111')[2]==1
def rc(n):
    x=bin(n)[2:];return J(x)==x
vals=[n for n in range(1,1024) if rc(n)]
direct=sorted(int(a+J(a),2) for k in range(1,6) for v in range(2**(k-1),2**k) for a in [bin(v)[2:]])
assert vals==direct and len(vals)==31
print('Natural binary',vals)
print('Uniform illustrative model only',Fraction(len(vals),1023),Fraction(len(vals),1023*100))
