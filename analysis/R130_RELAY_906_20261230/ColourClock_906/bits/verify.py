"""python3 -B verify.py target_directory"""
import csv, itertools, sys
from pathlib import Path
from local import angles, run, seeds, dense
from recover import F, one_pair, record, restore

out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=True)
def write(name,header,rows):
    with (out/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)

def check():
    for n in range(1,4):
        for sign in [1,-1]:
            trials=events=longest=0
            for i in range(16**n):
                w=f'{i:0{n}X}'
                if not all(map(any,zip(*angles(w)))):
                    continue
                occ,log=record(w,sign)
                assert restore(occ,log,sign)==w,(w,sign,log)
                trials+=1
                events+=sum(map(len,log))
                longest=max(longest,len(log))
            yield n,sign,trials,events,longest

def pair_test():
    for a,b,r,s in itertools.product([1,2,3],[1,2,3],[1,2],[1,-1]):
        first=(a,b)
        last=tuple(F(c,r,s) for c in first)
        x,y=(sum(c>>1 for c in v)for v in (first,last))
        orient=next((v[0]>>1 for v,z in [(first,x),(last,y)] if z==1),None)
        assert one_pair(x,y,r,s,orient)==(first,last)
    for s in (1,-1):
        assert all((i[0][2],i[0][3])==(j[0][3],j[0][2]) for i,j in zip(run('7',s,6),run('B',s,6)))

words=seeds()
R={(w,s):run(w,s,12)for w in words for s in [1,-1]}
def signature(w,mode,k,f):
    return tuple(tuple(tuple((a,b,f(x,y,d))for a,b,x,y,d in e)for e in R[w,s][:k])
                 for s in mode)
def size(mode,k,f):
    return len({signature(w,mode,k,f)for w in words})
signs=[(1,),(-1,),(1,-1)]
modes=['plus','minus','both']
def g3(x,y,d):
    return int(3 in (x,y))
def gates():
    args=list(itertools.combinations_with_replacement((1,2,3),2))
    good=[]
    for i in range(32):
        f=lambda x,y,d:(i>>args.index(tuple(sorted((x,y)))))&1
        v=[size(m,k,f)for k in (1,2)for m in signs]
        if v[3:5]==[36,36]:
            good.append(i)
        yield [i]+[f(x,y,None) for x,y in args]+v
    assert good==[11]

def channels():
    for label,f in [
        ('E',lambda x,y,d:0),('edit',lambda x,y,d:d),
        ('upper_A',lambda x,y,d:x>>1),
        ('upper_sum',lambda x,y,d:(x>>1)+(y>>1)),
        ('upper_XOR',lambda x,y,d:(x>>1)^(y>>1)),
        ('upper_AB',lambda x,y,d:(x>>1,y>>1)),('has3',g3)]:
        for mode,name in zip(signs,modes):
            yield [label,name]+[size(mode,k,f)for k in (1,2,3,4,6,12)]

def show(w,s,k):
    return '/'.join(' '.join(f'{a}{b}={g3(x,y,d)}' for a,b,x,y,d in e)or '.'
                    for e in R[w,s][:k])
def view():
    for w in words:
        occ,plus=record(w,1)
        _,minus=record(w,-1)
        assert restore(occ,plus,1)==restore(occ,minus,-1)==w
        yield [w,show(w,1,2),show(w,-1,2),show(w,1,1)+'|'+show(w,-1,1),
               len(plus),len(minus)]
def binary_limit():
    cases=('90','B0','60','E0','70','D0')
    records={}
    for w in cases:
        z=dense.parse(w)
        for _ in range(4):
            _,z=dense.step(z,1)
        assert z==dense.parse(w)
        for sign in (1,-1):
            trace=run(w,sign,4)
            assert [t for t,e in enumerate(trace) if e]==([0,2] if sign>0 else [1,3])
            assert all(i==j==d==0 for e in trace for i,j,x,y,d in e)
            records[w,sign]=tuple((x,y) for e in trace for i,j,x,y,d in e)
        assert records[w,1]==records[w,-1][::-1]
    best=0
    for table in range(1<<9):
        signals={tuple((table>>(3*(x-1)+y-1))&1 for x,y in records[w,1]) for w in cases}
        best=max(best,len(signals))
    assert best==4

def repeated():
    for s in (1,-1):
        candidates=('96F','6F9','F96')
        assert len({signature(w,(s,),3,lambda x,y,d:d) for w in candidates})==1
        for w in candidates:
            z=dense.parse(w)
            for _ in range(3):
                _,z=dense.step(z,s)
            assert dense.parse(w) in [z[i:]+z[:i] for i in range(len(z))]

pair_test()
binary_limit()
repeated()
write('restore','n sign words bits_total max_ticks',check())
write('sensors','gate g11 g12 g13 g22 g23 g33 p1 m1 b1 p2 m2 b2',gates())
write('channels','readout mode k1 k2 k3 k4 k6 k12',channels())
write('table','word plus2 minus2 both1 adaptive_ticks_plus adaptive_ticks_minus',view())
print('OK')
