"""Independent 7BC derivation by a nilpotent generating polynomial, no wave functions."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
import csv,os
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
def polynomial(word):
    positions=[]
    for j in range(3):
        a=2*j;b=a+1
        u,v=word[a],word[b]
        if u==v==1:positions.extend(((a,None),(None,b)))
        elif u==v==2:positions.extend(((None,b),(a,None)))
        else:positions.append((a,b))
    # After Q, B stays here, A comes from the next site.
    p={0:1}
    for (_,b),(a,_) in zip(positions,positions[1:]+positions[:1]):
        if b is None or a is None or word[b]==1:continue
        mask=(1<<b) | ((1<<a) if word[a]!=1 else 0)
        assert all(mask&key==0 for key in p)
        p.update({mask|key:value*(5-2*word[b])for key,value in p.items()})
    return {**p,**{64|key:(len(positions)-3)*value for key,value in p.items()}}
def mul(a,b):
    z=Counter()
    for u,x in a.items():
        for v,y in b.items():
            if u&v==0:z[u|v]+=x*y
    return {i:q for i,q in z.items() if q}
def generate():
    raw=Counter()
    for word in product((1,2,3),repeat=6):raw.update(polynomial(word))
    assert raw[0]==729
    x={i:raw[i] for i in raw if i and raw[i]};power={0:1};log=Counter()
    for k in range(1,8):
        power=mul(power,x)
        for i,q in power.items():log[i]+=F((-1)**(k+1)*q,k*729**k)
    assert not mul(power,x)
    with open('direct.csv','w') as f:
        w=csv.writer(f);w.writerow(['mask','ports','D_factor','raw','connected'])
        for i in range(1,128):
            w.writerow([i,''.join('XYXYXY'[j] if i>>j&1 else '.' for j in range(6)),i>>6,F(raw[i],729),log[i]])
    with open('quadratures.csv') as f:
        for r in csv.DictReader(f):
            if r['pattern']=='7BC' and r['word'] in ('XYXYXY','YXYXYX'):
                assert F(r['K6'])==log[63] and F(r['K7_factor'])==log[127]
    print('raw',F(raw[63],729),F(raw[127],729),'connected',log[63],log[127])
if __name__=='__main__':generate()
