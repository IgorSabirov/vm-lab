#!/usr/bin/env python3
"""События в двухканальном F=QI. Запуск python3 -B experiment.py."""
from itertools import product
from pathlib import Path
import csv
import hashlib
import json
import r130_reference as ref

HERE = Path(__file__).resolve().parent
EPS = (1, -1)
REF_HASH = "d46a47443e610ffe42a0160aaae0487e6c0a9be9e6b96bf72ce39962cf7cf9a1"
assert hashlib.sha256((HERE / 'r130_reference.py').read_bytes()).hexdigest() == REF_HASH
assert __debug__
def H(s): return ''.join(f'{v:X}' for v in s)
def named(a): return ref.named(tuple(int(x,16) for x in a))
def T(x): return ref.interact(ref.r2(x),EPS)
def f(x): return ref.forward(x,EPS)
def b(x): return ref.backward(x,EPS)
def word(x): return H(ref.word(x))
def rot(a): return min(a[i:]+a[:i] for i in range(len(a)))
def save(name,rows):
    with open(HERE/name,'w',newline='',encoding='utf8') as fp:
        w=csv.DictWriter(fp, fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

# Независимый оператор с пассивными метками V (10) и U (5).
# Состояние каждого места — (маска, маска отмеченных битов).
def pair(a): return tuple((int(s,16),15 if s=='F' else 0) for s in a)
def plain(x): return H([v for v,m in x])
def labels(x): return H([m for v,m in x])
def inter(x):
    changes={(1,2):3,(8,4):12}
    if (x[-1][0],x[0][0]) in changes: x=x[-1:]+x[:-1]
    i=0
    y=[]
    while i<len(x):
        v,m=x[i]
        if v in (3,12):
            assert not m
            y.extend([(s,0) for s in ((1,2) if v==3 else (8,4))])
        elif i+1<len(x) and (v,x[i+1][0]) in changes:
            i+=1
            assert not (m|x[i][1])
            y.append((v|x[i][0],0))
        else: y.append(x[i])
        i+=1
    return tuple(y)
def shift(x,inverse=False):
    a,b=(10,5) if inverse else (5,10)
    return tuple(tuple((v&b)|(w&a) for v,w in zip(left,right))
                 for left,right in zip(x,x[1:]+x[:1]))
def reverse(x):
    return inter(tuple(tuple(int(f'{c:04b}'[::-1],2) for c in s) for s in x))
def arc(x):
    """Фактическое q и δ из подсчёта делений и слияний на открытой дуге."""
    n=len(x)
    u,=[i for i,(_,m) in enumerate(x) if m&5]
    v,=[i for i,(_,m) in enumerate(x) if m&10]
    q=(u-v)%n or n
    inner=''.join(f'{x[(v+i)%n][0]:X}' for i in range(1,q))
    delta=inner.count('C')+inner.count('3')-inner.count('12')-inner.count('84')
    raw=q+delta-1
    y=shift(inter(x))
    assert all(m in (0,5,10,15) and (m&w)==m for w,m in x)
    assert raw>=0
    u1,=[i for i,(_,m) in enumerate(y) if m&5]
    v1,=[i for i,(_,m) in enumerate(y) if m&10]
    assert raw==(u1-v1)%len(y)
    return q,delta,raw
def certificate(a):
    """Проверка локального тождества с произвольно длинными пустыми промежутками."""
    z=pair(a)
    for _ in range(32): z=shift(inter(z))
    assert rot(plain(z))==rot(word(advance(named(a),32)))
    n=len(z)
    ends=[i for i in range(n) if z[i][0] and
          all(z[(i+1+j)%n][0]==0 for j in range(10))]
    assert ends
    blocks=[]
    empty=((0,0),)
    for k,(i,j) in enumerate(zip(ends,ends[1:]+ends[:1])):
        seg=tuple(z[(i+t)%n] for t in range(1,1+((j-i)%n or n)))
        gap=len(seg)-len(plain(seg).lstrip('0'))
        w=seg[gap:]
        padded=empty+w+empty
        p=shift(inter(padded))[:-1]
        assert gap>=1 and p==padded
        assert word(f(named(plain(padded))))[:-1]==plain(padded)
        blocks.append(dict(seed=a,t0=32,block_index=k,gap_before=gap,
                  block=plain(w),labels=labels(w),local_image=plain(p),growth=len(ends)))
    assert sum(r["gap_before"]+len(r["block"]) for r in blocks)==len(z)
    return blocks

def advance(x,k):
    for i in range(k): x=f(x)
    return x

def scan():
    """Перебор всех входов {0,6,9,F} длины ≤4 с одной F и соседних предысторий."""
    rows=[]
    for n in range(1,5):
        for symbols in product('069F', repeat=n):
            a=''.join(symbols)
            if a.count('F')!=1 or rot(a)!=a: continue
            x=named(a)
            y=pair(a)
            assert ref.equal(T(x),x)
            before=word(b(x))
            r=[]; p=None; pn=None; t0=None
            for t in range(33):
                assert rot(plain(y))==rot(word(x))
                if t and 'F' in labels(y): r.append(t)
                if t and p is None and rot(plain(y))==a:
                    assert rot(y)==rot(pair(a))
                    p=t
                if t and pn is None and ref.equal(x,named(a)): pn=t
                if t and t0 is None and ref.equal(x,T(x)): t0=t
                arc(y)
                if t<32: y=shift(inter(y)); x=f(x)
            rows.append(dict(seed=a,previous=before,marked_F_to_32=' '.join(map(str,r)),word_period_to_32=p,
                             named_period_to_32=pn,T_return_to_32=t0,length_at_32=len(y)))
    assert len(rows)==40
    tails=[]
    escaped=[r for r in rows if r['named_period_to_32'] is None]
    assert len(escaped)==13 and sum(bool(r['marked_F_to_32']) for r in escaped)==6
    assert all(len(r['marked_F_to_32'].split())<=1 for r in escaped)
    for row in rows:
        a=row['seed']
        if row['named_period_to_32'] is None:
            blocks=certificate(a)
            assert len(blocks)==1
            tails.extend(blocks)
            row['class']='growth'
        else:
            assert row['word_period_to_32']
            row['class']='periodic'
    for a,k in (('969090F06696',4),('0060069009',2)):
        blocks=certificate(a)
        assert len(blocks)==k
        tails.extend(blocks)
    for row in rows:
        if len(row['seed'])<4:
            assert all(v['class']==row['class'] for v in rows if sorted(v['seed'])==sorted(row['seed']))
    save('certificates.csv',tails)
    save('scan.csv',rows)
    return rows

def family():
    rows=[]
    for k in range(33):
        n=2*k+4
        for motif in ('906','960'):
            a='F'+'0'*k+motif+'0'*k
            x0=named(a); x=x0; z=pair(a)
            hits=[]; p=None; pn=None
            for t in range(2*n-1):
                assert rot(plain(z))==rot(word(x))
                if t and 'F' in labels(z): hits.append(t)
                if t and p is None and rot(z)==rot(pair(a)): p=t
                if t and pn is None and ref.equal(x0,x): pn=t
                if motif=='906':
                    assert ('F' in labels(z))==(t%(n-1)==0)
                    if 2<=t<=n-2:
                        m=n-1
                        bits=[0]*m
                        for pos,v in ((0,10),(k+1,8),(k+2,2),
                                      (n-1-t,5),(k+1-t,1),(k+2-t,4)):
                            bits[pos%m]+=v
                        assert rot(plain(z))==rot(H(bits))
                elif t:
                    assert arc(z)==(n-1,1,n-1)
                if t<2*n-2:
                    z=shift(inter(z)); x=f(x)
            if motif=='906': assert (p,pn)==(n-1,2*n-2)
            else: assert not hits and p is None and pn is None
            rows.append(dict(k=k,seed=a,n=n,tmax=2*n-2,t_marked_F=' '.join(map(str,hits)),
                        mask_period_in_window=p,named_period_in_window=pn))
    save('family.csv',rows)

def preimages():
    """Все индексированные слова без F, длина от 1 до 4."""
    rows=[]; found=set()
    def packs(z): return tuple(sum((s&m)==m for s,_ in z) for m in (5,10))
    for n in range(1,5):
        hits=total=0
        for tup in product(range(15),repeat=n):
            z=tuple((s,0) for s in tup)
            out=shift(inter(z))
            assert packs(z)==packs(out)
            total+=1
            if any(s==15 for s,_ in out):
                hits+=1
                a=rot(plain(out))
                if a in ('06F9','09F6'): found.add((rot(plain(z)),a))
        assert total==15**n
        rows.append(dict(n=n,without_F=total,with_F_next=hits))
    assert found=={('3ED','06F9'),('48B7','09F6')}
    assert sum(r['with_F_next'] for r in rows)==8361
    return rows

def run():
    rows=[]; stats={}
    for a in ('06F9','09F6','0F96','969090F06696','0060069009','384','069'):
        x0=named(a)
        x=y=x0
        active=a.count('F')==1
        symmetric=ref.equal(T(x),x)
        plus=minus=pair(a)
        idx=len(rows)
        for t in range(33):
            if symmetric:
                assert ref.equal(y,T(x))
                assert len(y)==len(f(x))
                assert rot(reverse(plus))==rot(minus)
            for sign,u,z in ((1,x,plus),(-1,y,minus)):
                assert ref.equal(f(b(u)),u) and ref.equal(b(f(u)),u)
                assert ref.equal(T(T(u)),u) and ref.equal(T(f(T(u))),b(u))
                assert rot(word(u))==rot(plain(z))
                assert rot(word(ref.interact(u,EPS)))==rot(plain(inter(z)))
                q,d,j=arc(z) if active else ('','','')
                if t or sign==1:
                    rows.append(dict(seed=a,t=t*sign,word=plain(z),named_projection=word(u),
                        marked=labels(z) if active else '',I_word=plain(inter(z)),length=len(z),
                        fixed_T=int(ref.equal(T(u),u)),base_named=int(ref.equal(x0,u)),
                        q_forward=q,delta_forward=d,raw_forward=j))
                if a=='06F9':
                    assert (q,d,j)==[(4,0,3),(3,-1,1),(1,0,0)][(t*sign)%3]
                    assert ('F' in labels(z))==(t%3==0)
                    assert ref.equal(x0,u)==(t%6==0)
                if a=='09F6':
                    assert ('F' in labels(z))==(t in (0,5))
                    if sign>0 and t>=5: assert (q,d,j)==(8,1,8)
                    if sign>0 and t>=6:
                        assert rot(z)==rot(tuple((int(v,16),int(v,16) if v in '5A' else 0)
                                                 for v in '0C0105'+'0'*(t-6)+'A02'))
                if a=='0F96' and sign>0 and t>=4:
                    assert rot(plain(z))==rot('0AC051'+'0'*(t-3)+'2')
                if a in ('069','384'): assert ref.equal(x0,u)==(t%4==0)
            if t<32:
                x=f(x); y=b(y)
                plus=shift(inter(plus)); minus=inter(shift(minus,True))
        rows[idx:]=sorted(rows[idx:],key=lambda r:r['t'])
        stats[a]=dict(fixed_T=symmetric, length_plus32=len(x),length_minus32=len(y),
                      repeats_as_marked_F=[r['t'] for r in rows[idx:] if 'F' in r['marked']] if active else None)
    save('traces.csv',rows)
    for before,after in [('3ED','06F9'),('8B74','09F6')]:
        assert rot(word(f(named(before))))==after
    family()
    scan_rows=scan()
    summary=dict(no_F_inputs=preimages(),periodic=27,growing=13,growing_with_one_reassembly=6,growing_without_reassembly=7,
                 time_radius=32,n_traces=len(rows),n_necklaces=len(scan_rows),examples=stats)
    (HERE/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print('classic OK',len(rows),'slices,',len(scan_rows),'cyclic seeds')

if __name__=='__main__': run()
