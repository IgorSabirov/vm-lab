"""Explicit, replaceable detector interface. No QD bit is reused as a colour."""
from fractions import Fraction as Fr
from collections import defaultdict
from arrighi_open_escape import WORDS
from functools import lru_cache
from pathlib import Path
import numpy as np
import engine as e
signs=[1,-1]
bits='VQMH'
def name(m): return ''.join(c for i,c in enumerate(bits) if m>>i&1) or 'QD'
markers={(r['letters'],int(r['j'])):float(r['recordable_P']) if int(r['loss']) else None for r in e.read('data/markers.csv')}
registered=[r for r in e.read('data/markers.csv') if int(r['loss'])]
assert len(registered)==82 and len(markers)==128
ref=np.mean([float(r['first_W_P']) for r in registered])
begin=min(float(r['recordable_P']) for r in registered)
E={(r['word'],int(r['sign']),int(r['cut'])):int(r['E']) for r in e.read('out/escape.csv')}
def motif(w,i):
    return (WORDS[w]*2)[i%24:i%24+4]
for r in e.records:
    w,i,h=r['word'],int(r['cut']),int(r['j'])
    assert motif(w,i)==r['letters'] and E[w,1,i]==int(r['escaped_bits'])
    assert E[w,1,(i+12)%24]==E[w,-1,i]
    assert markers[r['letters'],h]==(float(r['recordable_P']) if int(r['loss']) else None)
def pair(r):return Fr(r['p']),Fr(r['p_dephased'])
small={(r['motif'],int(r['sign']),r['law'],int(r['j'])):pair(r)for r in e.read('out/color.csv')}
@lru_cache(None)
def full():
    a={(r['word'],int(r['cut']),int(r['sign']),r['law'],int(r['j'])):pair(r)for r in e.read('out/color24.csv')}
    for r in e.read('out/full_ring.csv'):
        if r['law'] not in ('S','G') or int(r['step'])>9:continue
        k=(r['word'],int(r['cut']),int(r['sign']),r['law'],int(r['step'])-1)
        assert a[k][0]==int(r['flag']),k
    return a
@lru_cache(None)
def prob(w,i,s,v,mode,dim):
    if not v or mode=='passive':return Fr(0)
    law=('S','G','solo','minus')[v]
    if v==3 and mode=='plus':law='plus'
    def p(tag,j):
        ind=int(mode=='dephase')
        if dim==4:return small[motif(w,i),s,tag,j][ind]
        return full()[w,i,s,tag,j][ind]
    k=0 if mode=='early' else 1
    x=[]
    for j in range(k,k+8):
        b=p('S',j);u=p(law,j)
        assert b in (0,1) and 0<=u<=1
        x.append(abs(u-b))
    return sum(x)/8
@lru_cache(None)
def series(w,s,m,mode='main',dim=24):
    # Fresh probe per readout. The average source is integrated once as a homogeneous history.
    tmap=defaultdict(Fr)
    for i in range(24):
        x=prob(w,i,s,m&3,mode,dim)
        shift=(-s if mode=='other' else s)
        for a,b in [(0,1-x),(shift,x)]:
            if not b:continue
            k=i if mode=='support' else (i+a)%24
            y=motif(w,i+a if mode=='support' else i)
            if mode=='revdrive' and s<0:y=y[::-1].translate(str.maketrans('12','21'))
            for h in range(8):
                t=markers[y,h] if m&4 else ref
                if t is not None:tmap[t]+=b*E[w,s,k]
    tot=sum(tmap.values())
    if m in (0,4):
        if m==0:assert tot==dict(A=608,B=640)[w]
        elif mode!='revdrive' or s==1:assert tot==dict(A=385,B=341)[w]
    if mode=='equal':
        for t in tmap:tmap[t]*=Fr(dict(A=608,B=640)[w],tot)
    if mode=='common':
        for t in tmap:tmap[t]*=Fr(608,tot)
    t=np.array(sorted(tmap),float)
    b=np.array([float(tmap[v]/4608)for v in t])
    assert min(b)>0 and min(t)>=begin
    return t,b,sum(tmap.values())
def compute(word,s,m,mode='main',dim=24,**opts):
    w=word
    t,b,tot=series(w,s,m,mode,dim)
    birth=(t[0] if mode=='first' else begin) if m&8 else 0.
    y,k=e.solve(w,law=(t,b),birth=birth,details=True,**opts)
    return y,k,t,b,tot
