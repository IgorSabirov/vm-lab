from pathlib import Path
from itertools import product
from random import Random
import json, sys
from model import seed_data
p=Path(sys.argv[1]);p.mkdir(parents=True,exist_ok=True)
g={}
def add(block,law,w,steps,detail=0):
    assert w
    g.setdefault(block,[]).append((law,w,steps,detail))
def dual(w):return ''.join(format(int(format(int(a,16),'04b')[::-1],2),'x') for a in w)
for n in range(1,7):
    for w in product('0123',repeat=n):
        for k in 'ABCD':add('enum',k,''.join(w),32)
for n in range(1,4):
    for w in product('0123456789abcdef',repeat=n):
        add('enumX','X',''.join(w),32)
for n in list(range(4,129))+[256,512,1024]:
    for law in 'ABCDX':
        for token in (['3','12','c','84'] if law=='X' else ['3','12']):
            add('probes',law,token.ljust(n,'0'),2*n+6,int(n in (6,32,128,1024)))
for k in 'AB':
    w=''.join(map(str,seed_data(k,1)))
    for law in 'ABCD':
        add('r131',law,w,1024,1)
for n in [16,32,64]:
    for j in range(12):
        r=Random(1201700+n*100+j)
        w=''.join(str(r.randrange(4)) for _ in range(n))
        for k in 'ABCD':add('sample',k,w,256,1)
for n in [8,16,32,64,128]:
    add('symm','X','96'.ljust(n,'0'),256,1)
    for j in range(4):
        r=Random(151501+n*100+j)
        w=''.join(r.choice('069f') for _ in range(n))
        assert w==dual(w)
        add('symm','X',w,256,1)
    for j in range(6):
        r=Random(1234300+n*100+j)
        w=''.join(format(r.randrange(16),'x') for _ in range(n))
        for z in [w,dual(w)]:add('pairs','X',z,256,1)
for n in [128,1024]:
    for lanes in (1,2):
        w=''.join(format(i,'x') for i in seed_data(str(n),lanes))
        if lanes==1:
            for k in 'ABCD':
                add('main'+str(n)+k,k,w,1024 if (n==128 or k=='A') else 256,1)
        else:
            for z in [w,dual(w)]:add('main'+str(n)+'X','X',z,256,1)
for block,rows in g.items():
    (p/(block+'.txt')).write_text(''.join(f'{block}_{i} {k} {w} {t} {f}\n' for i,(k,w,t,f) in enumerate(rows)))
print({k:len(r) for k,r in g.items()}, sum(map(len,g.values())))
