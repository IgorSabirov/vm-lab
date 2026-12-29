"""Python 3.10+. Run python3 -B native_a/audit.py --verify or --out NEW_DIRECTORY."""
import argparse, csv, hashlib, importlib.util, io, sys
from itertools import product
from pathlib import Path
from collections import defaultdict
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
SHA='72f206c76097ba07018f632eb5b0e2c210588bf329e4eaf5ebb3c4b1fad23ef9'
X=(1,-1)
C1=(1,)
def load(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    spec=importlib.util.spec_from_file_location('r130',path)
    r=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(r)
    return r
def named(w):return r.named(tuple(int(a,16) for a in w))
def fmt(x):return ''.join(format(a,'X') for a in r.word(x))
def rot(x):return min(x[i:]+x[:i] for i in range(len(x)))
def canon(x):return rot(fmt(x))
def Q(w,s):
    ma,mb=(5,10) if s>0 else (10,5)
    return ''.join(format((int(a,16)&mb)|(int(b,16)&ma),'X') for a,b in zip(w,w[1:]+w[:1]))
def I(w):
    if w[-1]+w[0] in ('12','84'):w=w[-1]+w[:-1]
    return w.replace('3','!').replace('C','?').replace('12','3').replace('84','C').replace('!','12').replace('?','84')
def counts(w):return w.count('3'),(w+w[0]).count('12'),w.count('C'),(w+w[0]).count('84')
def quick(w,s):return Q(I(w),1) if s>0 else I(Q(w,-1))
def full(x,s,e):
    y=(r.forward if s>0 else r.backward)(x,e)
    assert canon(y)==rot(quick(fmt(x),s))
    assert r.equal(x,(r.backward if s>0 else r.forward)(y,e))
    return y
def T(x):return r.interact(r.r2(x),X)
def traces():
    rows=[('model','seed','direction','source_phase_t','input_cyclic_min','before_I_cyclic_min',
           'split3','merge12','splitC','merge84','output_cyclic_min','n_before','n_after')]
    selected=[('X','112248',X,5),('X','121248',X,5),('Xquiet','142482',X,5),('Xquiet','144282',X,5),
              ('C1','112122',C1,7),('C1','112212',C1,7)]
    result={}
    for model,seed,e,n in selected:
        trace=[named(seed)]
        for _ in range(n):trace.append(full(trace[-1],1,e))
        result[seed]=[canon(x) for x in trace]
        for t,x in enumerate(trace):
            for s in [1,-1]:
                if not 0<=t+s<=n:continue
                y=full(x,s,e)
                assert r.equal(y,trace[t+s])
                u=x if s==1 else r.transport(x,len(e),True)
                h=canon(u)
                assert h==rot(fmt(x) if s==1 else Q(fmt(x),-1))
                a,b,c,d=counts(h); assert len(y)-len(x)==a-b+c-d
                rows.append((model,seed,s,t,canon(x),h,a,b,c,d,canon(y),len(x),len(y)))
            if e==X:
                assert r.equal(T(T(x)),x)
                if t<n:assert r.equal(full(T(x),-1,e),T(trace[t+1]))
    for w,line in {'112248':'112248 09126 1962 1C23 03030C',
                   '121248':'121248 0936 19062 18423 03483',
                   '142482':'142482 060834 0420906 0218424 003486',
                   '144282':'144282 028344 0029064 0003846 00106C2'}.items():
        assert result[w][:5]==[rot(a) for a in line.split()]
    for w in ['142482','144282']:
        assert counts(w)==(0,0,0,0)
        assert counts(result[w][1])==(1,0,0,0)
        assert counts(result[w][2])==(0,0,0,0)
        assert rot(result[w][2].replace('0',''))==rot('4296')
    assert counts(result['142482'][3])==(0,0,0,1)
    assert counts(result['144282'][3])==(1,0,0,1)
    assert result['112122'][5]=='00210021021' and result['112212'][5]=='00210201021'
    assert all(rot(result[w][5].replace('0',''))=='121212' for w in ['112122','112212'])
    assert [counts(result[w][6]) for w in ['112122','112212']]==[(3,0,0,0),(2,0,0,0)]
    return rows
def gap_test():
    data=[('h','direction','inside_before_I','cases','delta_n_from_gap')]
    for h in range(7):
        w='9'+'0'*h+'6'
        for s in (1,-1):
            mid=('C' if s==1 else '3') if not h else (('8'+'0'*(h-1)+'4') if s==1 else ('1'+'0'*(h-1)+'2'))
            contribution=1 if not h else -1 if h==1 else 0
            k=0
            for size in range(3):
                for uu in product('0123456789ABCDEF',repeat=size):
                    x=named(w+''.join(uu))
                    u=r.interact(x,X) if s>0 else x
                    raw=fmt(u)
                    assert raw.startswith(w)
                    after=r.transport(u,2,s<0)
                    assert fmt(after)==Q(raw,s)
                    assert fmt(after)[:h+1]==mid
                    k+=1
                    common=fmt(after)[h+1:]
                    alt=('C' if s>0 else '3')+common
                    change=len(r.interact(after,X))-len(after)
                    altchange=len(r.interact(named(alt),X))-len(alt)
                    assert change-altchange==contribution-1
            assert k==273
            data.append((h,s,mid,k,contribution))
    return data
def census():
    table=[('N','all_ordered_words','with_all_four_types','matched_exteriors_at_t2','matching_ordered_seed_pairs')]
    for n in range(1,7):
        arrays=defaultdict(lambda:[set(),set()]); total=both=0
        for t in product('1248',repeat=n):
            total+=1
            if len(set(t))!=4:continue
            both+=1
            start=''.join(t)
            x=named(start)
            for _ in range(2): x=full(x,1,X)
            w=fmt(x)
            for i in range(len(w)):
                rotw=w[i:]+w[:i]
                for h,p in enumerate(('96','906')):
                    if rotw.startswith(p):arrays[rotw[len(p):]][h].add(start)
        assert total==4**n
        pairs=set();ext=0
        for a,b in arrays.values():
            if a and b:
                ext+=1;pairs.update(product(a,b))
        if n==6:assert ('112248','121248') in pairs
        table.append((n,total,both,ext,len(pairs)))
    return table
def main():
    p=argparse.ArgumentParser();p.add_argument('--ref',type=Path)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--verify',action='store_true');g.add_argument('--out',type=Path)
    a=p.parse_args()
    if not __debug__:raise RuntimeError('do not use -O')
    candidates=[HERE.parent/'inputs/r130_reference.py',HERE.parent/'study/inputs/r130_reference.py']
    path=a.ref or next(q for q in candidates if q.exists())
    global r
    r=load(path)
    tables={'traces.csv':traces(),'gaps.csv':gap_test(),'pairs.csv':census()}
    for name,data in tables.items():
        f=io.StringIO();csv.writer(f,lineterminator='\n').writerows(data);b=f.getvalue().encode()
        if a.verify:assert (HERE/name).read_bytes()==b
        else:
            a.out.mkdir(parents=True,exist_ok=True)
            (a.out/name).write_bytes(b)
        print(name,len(data)-1,hashlib.sha256(b).hexdigest())
    print('PASS')
if __name__=='__main__':main()
