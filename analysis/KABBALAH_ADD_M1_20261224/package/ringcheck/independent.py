#!/usr/bin/env python3
"""Independent R130 check using finite tables on binary strings. No project imports."""
import sys, csv, itertools, collections, json
from pathlib import Path
from functools import lru_cache
from fractions import Fraction
src,out=map(Path,sys.argv[1:])
def read(path):
    with path.open(encoding='utf-8') as f: return list(csv.DictReader(f,delimiter='\t'))
def save(filename,rows):
    with (out/filename).open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader(); w.writerows(rows)
# The row (p,a,q) means pX -> atom a, address qX, for every continuation X.
def atom(i): return (('',i,''),)
@lru_cache(65536)
def pick(table,b):
    if len(table)==1:
        p,a,q=table[0]
        assert p==''
        return (('',a,q+b),)
    return tuple((p[1:],a,q) for p,a,q in table if p.startswith(b))
@lru_cache(65536)
def combine(l,r):
    # Each subtree is already reduced, so at most the new root can collapse.
    if len(l)==len(r)==1:
        _,a,q=l[0]; _,b,s=r[0]
        if a==b and q.endswith('0') and s==q[:-1]+'1':
            return (('',a,q[:-1]),)
    return tuple((bit+p,a,q) for bit,tab in (('0',l),('1',r)) for p,a,q in tab)
def show(table):
    if len(table)==1:
        _,i,q=table[0]
        return q[::-1].translate(str.maketrans('01','LR'))+str(i)
    return '('+show(pick(table,'0'))+'+'+show(pick(table,'1'))+')'
def canonical(x):
    # Ordered rings, no reflections.
    return min(x[i:]+x[:i] for i in range(len(x)))
def init(word): return tuple((int(x,16),atom(i)) for i,x in enumerate(word))
def word(x): return ''.join(format(m,'x') for m,v in x)
def move(x,back):
    m=5 if back else 10
    return canonical(tuple(((a&m)|(b&(15-m)),combine(pick(z,'1'),pick(w,'0')))
                           for (a,z),(b,w) in zip(x,x[1:]+x[:1])))
split={3:(1,2),12:(8,4)}
merge={v:k for k,v in split.items()}
def interact(x):
    y=[]; records=[]; divorced=[]; united=[]
    for i,(a,z) in enumerate(x):
        b,w=x[(i+1)%len(x)]
        if a in split:
            l,r=pick(z,'0'),pick(z,'1')
            y.extend(zip(split[a],(l,r))); divorced.append((l,r))
            records.append((a,1,l,r))
        elif (a,b) in merge:
            u=combine(z,w)
            y.append((merge[a,b],u)); united.append(u)
            records.append((a,2,u))
        else:
            records.append((a,0))
            if (x[i-1][0],a) not in merge: y.append((a,z))
    return canonical(tuple(y)),(tuple(sorted(divorced)),tuple(sorted(united))),canonical(tuple(records))
def first_period(s):
    # Minimal tiling of the cyclic record from prefix-function borders.
    pi=[0]*len(s)
    for k in range(1,len(s)):
        j=pi[k-1]
        while j and s[k]!=s[j]: j=pi[j-1]
        pi[k]=j+(s[k]==s[j])
    p=len(s)-pi[-1]
    return p if len(s)%p==0 else len(s)
def period_mode(x,mode):
    v=x
    for t in range(1,49):
        v=move(v,False) if mode=='Q' else interact(v)[0]
        if v==x: return t
    raise ValueError('No return in control')
def walk(start,direction):
    x=start; states=[]; ops=[]; marks=[]
    for t in range(4096):
        states.append(x)
        mid,obs,marked=interact(x if direction==1 else move(x,True))
        x=move(mid,False) if direction==1 else mid
        ops.append(obs); marks.append(marked)
        if x==start: return states,ops,marks
    raise ValueError('Run limit',word(start))
def arrays(ops):
    return [tuple(sorted(combine(u,v) for u,v in pairs)) for pairs,merges in ops],[m for p,m in ops]
def offsets(a,b):
    return [d for d in range(len(a)) if b[d:]+b[:d]==a]
def plain(obs):
    ((a,b),),(c,)=obs
    return (a,b,c)
def original_set(parts):
    codes=collections.defaultdict(list)
    for u in parts:
        for p,a,q in u: codes[a].append(q)
    for words in codes.values():
        assert all(not q.startswith(p) for i,p in enumerate(words) for j,q in enumerate(words) if i!=j)
        assert sum(Fraction(1,2**len(q)) for q in words)==1
    assert set(codes)==set(range(8))
def known(ops):
    a,b,c=plain(ops)
    return {a,b,pick(c,'0'),pick(c,'1')}
def details(key,state,ops,rev):
    X=state[0]; n=len(state)
    assert len(set(map(word,state)))==1
    assert len(set(ops))==n
    for sign,series in ((1,ops),(-1,rev)):
        s,m=arrays(series)
        lag,=offsets(s,m)
        assert lag==2
        seen=set(); fields=[]
        for t,o in enumerate(series):
            a,b,c=plain(o)
            assert combine(a,b)==plain(series[(t+lag)%n])[2]
            traces.append(dict(root=key,sign=sign,t=t,split=show(combine(a,b)),left=show(a),right=show(b),merged=show(c)))
            seen.update(known(o)); fields.append(len(seen))
        assert fields[:5]==[4,8,10,11,12] and len(seen)==n
        original_set(seen)
    # Recover the spatial cycle by following adjacency of split outputs.
    successor=dict(plain(o)[:2] for o in ops)
    order=[plain(ops[0])[0]]
    while successor[order[-1]]!=order[0]:
        assert len(order)<n
        order.append(successor[order[-1]])
    assert len(order)==n==len(successor)
    shift=order.index(plain(ops[1])[0])
    assert all(plain(o)[:2]==(order[(i*shift)%n],order[(i*shift+1)%n]) for i,o in enumerate(ops))
    for d in (1,-1):
        seen=set()
        for t in range(5):
            seen.update(known(ops[d*t]))
            missing=','.join(str(j) for j,v in enumerate(order) if v not in seen)
            memory.append(dict(root=key,direction=d,length=t+1,known=len(seen),unknown=missing))
    triples=[t for t in itertools.combinations(range(n),3) if len(set().union(*(known(ops[j]) for j in t)))==n]
    assert all(len(known(a)|known(b))<n for a,b in itertools.combinations(ops,2))
    split_list,merge_list=arrays(ops)
    delay,=offsets(split_list,merge_list)
    after,=offsets(merge_list,split_list)
    assert after+delay==n
    return dict(root=key,shift=shift,period=n,reassemble=delay,split_again=after,triples=len(triples),
        which_triples=';'.join(','.join(map(str,t)) for t in triples),Q_period=period_mode(X,'Q'),
        I_period=period_mode(X,'I'),H=' '.join(map(show,order)))
def summarize(key):
    X=init(key)
    assert canonical(X)==X
    states,ops,marks=walk(X,1)
    backwards,rev,rev_marks=walk(X,-1)
    assert backwards==[X]+states[:0:-1]
    masks=[canonical(word(s)) for s in states]
    p=first_period(masks); P=len(states)
    if p==1: fixed.append(details(key,states,ops,rev))
    s,m=arrays(ops); inv=lambda xs:collections.Counter(itertools.chain.from_iterable(xs))
    return dict(root=key,mask_period=p,named_period=P,output_period=first_period(ops),
        with_separate_mask=first_period(list(zip(masks,ops))),with_positions=first_period(marks),
        reverse_with_positions=first_period(rev_marks),active_phases=sum(bool(a or b) for a,b in ops),
        same_inventory=int(inv(s)==inv(m)),merge_offsets=','.join(map(str,offsets(s,m))))
def compare(tag,actual,expected):
    assert len(actual)==len(expected)
    for row,ref in zip(actual,expected):
        got={k:str(v) for k,v in row.items()}
        assert got==ref,(tag,got,ref)
        audit.append(dict(table=tag,key='/'.join(str(row[k]) for k in ('root','direction','length','t') if k in row),
                          fields=len(got),differences=0,tolerance=0,status='PASS'))
    save('check_'+tag+'.tsv',actual)
    print(tag,'rows',len(actual),'fields',len(expected[0]),'PASS')
try:
    assert False
except AssertionError: pass
else: raise RuntimeError('Enable asserts')
roots=[row['root'] for row in read(src.parent/'ADD_Restart'/'results'/'lifts.tsv') if int(row['named_period'])>0]
assert len(roots)==len(set(roots))
fixed=[]; memory=[]; traces=[]; audit=[]
cycles=[summarize(key) for key in roots]
fixed.sort(key=lambda r:r['root'])
memory.sort(key=lambda r:(r['root'],-r['direction'],r['length']))
compare('cycles',cycles,read(src/'cycles.tsv'))
compare('fixed',fixed,read(src/'fixed.tsv'))
compare('memory',memory,read(src/'memory.tsv'))
expected=[]
for row in read(src/'traces.tsv'):
    a,b,c=row['reverse_products'].split()
    t=int(row['t'])
    expected.append(dict(root=row['root'],sign=1,t=str(t),**{k:row[k] for k in ['split','left','right','merged']}))
    expected.append(dict(root=row['root'],sign=-1,t=str((-t)%12),split=None,left=a,right=b,merged=c))
for row in expected:
    if row['sign']==-1:
        row['split']=next(v['merged'] for v in expected if v['root']==row['root'] and int(v['sign'])==1 and int(v['t'])==(-int(row['t'])-1)%12)
    row['sign']=str(row['sign'])
key=lambda r:(r['root'],int(r['sign']),int(r['t']))
compare('traces',sorted(traces,key=key),sorted(expected,key=key))
save('comparison.tsv',audit)
negative,neg_ops,_=walk(init('000'),1)
assert len(negative)==2 and all(o==((),()) for o in neg_ops)
positive=next(v for v in cycles if v['root']=='069')
assert (positive['mask_period'],positive['named_period'])==(2,4)
outcome={'rows':len(cycles),'full_phases':sum(v['named_period'] for v in cycles),
        'active_phases':sum(v['active_phases'] for v in cycles),'complete_period':{k:sum(v[k]==v['named_period'] for v in cycles)
        for k in ['output_period','with_separate_mask','with_positions','reverse_with_positions']},
        'fixed':[v['root'] for v in fixed],'000_inactive_period':len(negative),'069_active_period':positive['named_period'],
        'fields_compared':sum(v['fields'] for v in audit),'different_fields':0}
print(json.dumps(outcome,indent=2))
(out/'summary.json').write_text(json.dumps(outcome,indent=2)+'\n',encoding='utf-8')
