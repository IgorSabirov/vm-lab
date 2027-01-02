"""Check third-step certificates using exact arithmetic only, outside the step."""
import ast
import csv
from fractions import Fraction
from pathlib import Path
import re
import sys

if not __debug__:
    raise SystemExit('Run without -O')
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
scale=1<<72
keys=[(law,s) for law in 'SG' for s in (1,-1)]
fields=('split_3','split_C','minus_merge_12','minus_merge_84')
events={(3,):0,(12,):1,(1,2):2,(8,4):3}
def lines(name):
    return (root/name).read_text(encoding='utf8').splitlines()

# Branch means from the first calculation, each on one initial site.
infinite={k:{} for k in keys}
checks={}
for line in lines('third.log'):
    law,s,body=line.split(maxsplit=2)
    if 'cylinders' in body:
        pat=ast.literal_eval(body.split(' cylinders')[0])
        idx=events[pat]
        key=law,int(s)
        assert idx not in infinite[key]
        p2,p3=body.split(' d2 ')[1].split(' d3 ')
        sign=1 if idx<2 else -1
        infinite[key][idx]=(sign*Fraction(p2),sign*Fraction(p3))
    else:
        cols=body.split()
        assert cols[0::3]==['plus','minus','gap']
        rank=law,int(s)
        assert rank not in checks
        checks[rank]=tuple(Fraction(cols[j]) for j in (1,4,7))
assert len(checks)==4
for law,s in keys:
    assert set(infinite[law,s])==set(range(4))
    for j in (0,1):
        p,m,g=checks[law,j+2]
        assert m-p==g
        assert sum(v[j] for v in infinite[law,s].values())==(p if s==1 else m)
assert checks['G',2][2]==Fraction(1090389204225,2**48)
assert checks['G',3][2]==Fraction(18652197646934510625,scale)
assert checks['S',2][2]==checks['S',3][2]==0

# Every radius, including the last two nontrivial seam sizes 9 and 10.
table={}
branches={}
with (root/'counts.csv').open(newline='',encoding='utf8') as f:
    for row in csv.DictReader(f):
        key=row['law'],int(row['sign'])
        n=int(row['n'])
        den=int(row['denominator'])
        assert den==256**n and (key,n) not in table
        values=[Fraction(int(row[name]),den) for name in fields]
        assert values[0]>=0 and values[1]>=0 and values[2]<=0 and values[3]<=0
        total=sum(values)
        assert total==Fraction(int(row['d3']),den)
        table[key,n]=total
        branches[key,n]=values
        if n>=11:
            assert values==[infinite[key][i][1] for i in range(4)]
assert set(table)=={(k,n) for k in keys for n in range(2,15)}
for key in keys:
    nominal=sum(v[1] for v in infinite[key].values())
    last=max(n for n in range(2,15) if table[key,n]!=nominal)
    assert last+1==(8 if key==('G',-1) else 9)
    thresholds={('S',1):(5,6,9,6), ('S',-1):(6,5,6,9),
                ('G',1):(6,5,9,6), ('G',-1):(5,6,5,8)}
    for i,first in enumerate(thresholds[key]):
        assert first==1+max(n for n in range(2,15)
            if branches[key,n][i]!=infinite[key][i][1])
    seam=[scale*(branches[key,8][i]-infinite[key][i][1]) for i in range(4)]
    assert seam==([0,0,-4063,0] if key[1]==1 else
                  [0,0,0,-4063] if key[0]=='S' else [0]*4)
for n in range(2,15):
    assert table[('S',1),n]==table[('S',-1),n]
    gap=table[('G',-1),n]-table[('G',1),n]
    assert gap>0
    if n>=8:
        assert scale*gap==18652197646934510625+(4063 if n==8 else 0)

# Reconstruct every integer in the seam log from the signed event table.
expected=[]
for law in 'GS':
    for s in (1,-1):
        key=law,s
        inf=table[key,14]
        cover=8 if key==('G',-1) else 11
        expected.append(f'{law} {s} max coverage {cover} infinite numerator / 2^72 {scale*inf}')
        for n in range(2,14):
            a=table[key,n]
            expected.append(f'{law} {s} {n} sum d3 {a*n*256**n} per-site correction on 2^72 scale {scale*(a-inf)}')
    for n in range(2,15):
        gap=table[(law,-1),n]-table[(law,1),n]
        expected.append(f'gap {law} {n} {scale*gap}')
assert lines('boundary.log')==expected

# Direct enumerations use the opposite nibble layout and no change of slice.
for n in (2,3,4):
    head,*direct=lines(f'ring{n}.log')
    assert head==(f'n={n} indexed starts {256**n}' if n<4 else
                  'n=4 weighted starts 4294967296 representatives 1073758336')
    assert len(direct)==4
    for (law,s),line in zip(keys,direct):
        r=re.fullmatch(r'([SG][+-]) d1 (\d+) d2 (\d+) d3 (\d+)',line)
        assert r and r[1]==law+('+' if s==1 else '-')
        assert Fraction(int(r[2]),n*256**n)==Fraction(255,32768)
        assert int(r[4])==table[(law,s),n]*n*256**n
print('Third step OK. 52 rows, four signed contributions, n=2..14.')
print('S gap 0. G gap on 2^72 scale 18652197646934510625 for n>=9, +4063 at n=8.')
