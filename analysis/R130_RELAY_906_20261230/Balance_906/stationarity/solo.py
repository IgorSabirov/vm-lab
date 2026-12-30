from itertools import product
from collections import Counter,defaultdict
from math import comb
import csv,sys
from pathlib import Path
ops=(0,2,1,3),(0,2,3,1)
inv=(0,2,1,3),(0,3,1,2)
def read(w):return tuple(((c&1)|((c&4)>>1),((c&2)>>1)|((c&8)>>2))for c in map(lambda x:int(x,16),w))
def show(w):return ''.join(format((a&1)+2*(b&1)+2*(a&2)+4*(b&2),'X')for a,b in w)
def I(w):
 v=[]
 for i,(a,b)in enumerate(w):
    x,y=w[(i+1)%len(w)];l,h=w[i-1]
    if a==b==1:v.extend([(1,0),(0,1)])
    elif a==b==2:v.extend([(0,2),(2,0)])
    elif (a,b,x,y)==(1,0,0,1):v.append((1,1))
    elif (a,b,x,y)==(0,2,2,0):v.append((2,2))
    elif (l,h,a,b)not in [(1,0,0,1),(0,2,2,0)]:v.append((a,b))
 return tuple(v)
def Q(w,s):return tuple((w[(i+s)%len(w)][0],b)for i,(a,b)in enumerate(w))
def L(w,s):
 k=ops if s>0 else inv
 return tuple((k[int(bool(b))][a],k[int(bool(a))][b])for a,b in w)
def G(w,s=1):return L(Q(I(w),1),1)if s>0 else I(Q(L(w,-1),-1))
def poids(w):return ''.join(str(sum(c>>i&1 for c in u))for i in (0,1)for u in zip(*w))
def orb(w):return min((w[i:]+w[:i]for i in range(len(w))),key=show)
def MM(w):return tuple(sum(bool(c)for c in u)for u in zip(*w))

def pulse(w,s):
    hits=[]
    for i,(a,b)in enumerate(w):
        x,y=w[(i+1)%len(w)]
        if a*b and (a,b)!=((2,2) if s==1 else (1,1)):hits.append((a,b))
        if s==1 and (a,b,x,y)==(0,2,2,0):hits.append((2,2))
        if s==-1 and (a,b,x,y)==(1,0,0,1):hits.append((1,1))
    return sorted(hits)
def verify(w):
    hit=pulse(w,1)
    assert hit==pulse(I(w),-1)
    q=G(w,-1)
    assert orb(G(q))==orb(w)
    assert orb(Q(L(w,-1),-1))==orb(I(q))
    assert MM(w)==MM(q)
    for i in [0,1]:
        c=[x[i]for x in w];b=[x[i]for x in q]
        assert sum(v%2 for v in c)==sum(v//2 for v in b)
        change=sum(v//2 for v in c)-sum(v%2 for v in b)
        assert change==c.count(3)-b.count(3)==sum((x[i]==3)-(x[i]==1)for x in hit)
def readcsv(path):
    with path.open()as f:return list(csv.DictReader(f))
def cycles(folder):
    raw=readcsv(folder/'cycles.csv');freq=Counter();pmax=Counter()
    for r in raw:
        w=read(r['state']);label=poids(w)
        assert str(r['kA'])+str(r['kB'])==label[:2]==label[2:]
        assert w==orb(w)
        assert len({w[i:]+w[:i]for i in range(len(w))})==int(r['multiplicity'])
        for s in [1,-1]:
            z=w;changes=0;top=0
            for t in range(int(r['period'])):
                assert not t or orb(z)!=w
                assert poids(z)==label
                verify(z);top=max(top,len(z));h=G(z,s);changes+=len(z)!=len(h);z=h
            assert orb(z)==w and changes==int(r['changes']) and top==int(r['max_length'])
        freq[len(w),label]+=int(r['multiplicity'])
    for r in readcsv(folder/'steady.csv'):
        assert not int(r['open']);n=int(r['N']);k=r['kA']+r['kB']
        assert int(r['cycles'])==freq[n,k+k]
    print(len(raw),'stationary representatives checked, both directions')
def examples(folder):
    with (folder/'examples.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n');out.writerow('start step state load MA MB events'.split())
        for a,t in [('96F',1),('3DE',3),('3DEA',3),('0E1816',1),('08090D',4),('07080B08',4),('00A458',9),('0058A4',9),('00300D0E',9),('906834',10)]:
            w=read(a);z=w
            for k in range(t):
                verify(z);g=pulse(z,1)
                out.writerow([a,k,show(orb(z)),poids(z),*MM(z),' '.join(str(x)+str(y)for x,y in g)])
                z=G(z)
            if a!='906834':assert orb(w)==orb(z)
    for r in range(65):
        w=read('3DE'+'A'*r)
        for k in ['09F'+'A'*r+'6','4B'+'A'*r+'78','A'*r+'3DE']:
            verify(w);w=G(w)
            assert orb(w)==orb(read(k))
def small(folder):
    for n in (1,2,3):
        for a in product('0123456789ABCDEF',repeat=n):
            w=read(''.join(a))
            if min(MM(w)):verify(w)
    checks=readcsv(folder/'loads.csv')
    for r in checks:
        if r['group'] in ('three','three_target','three_other','2222','all'):
            assert r['sum_pa']==r['sum_pb']and r['sum_xa']==r['sum_xb']
        if r['group']=='three_target':assert int(r['words'])==comb(int(r['N']),3)**2*36
        if r['group']=='2222':assert int(r['words'])==comb(int(r['N']),2)**4
        assert int(r['hit64'])+int(r['no_hit_open'])+int(r['no_hit_cycle'])==int(r['words'])
    assert sum(int(r['words']) for r in checks if r['sign']=='1' and(r['group']=='all'or(int(r['N'])>5 and r['group']in('three_other','2222'))))==5274892
if __name__=='__main__':
    assert __debug__;root=Path(sys.argv[1]);cycles(root);small(root);examples(root)
