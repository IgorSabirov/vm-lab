"""Single-trajectory observations and pairwise scoring, using the existing G."""
import csv, gzip, io, sys
from collections import Counter
from hashlib import sha256
from itertools import product
from pathlib import Path
from zipfile import ZipFile
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'sweep'))
import dense
dense.law='G'
assert __debug__
assert sha256(Path(dense.__file__).read_bytes()).hexdigest()=='cc1a63eca348242880ab455fcb88af409d8ce0aa4bbc4adceee067fe4772d9d3'

def write(name,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def pair(m):
    return ((m&1)+((m&4)>>1),((m&2)>>1)+((m&8)>>2))

def H(z):
    cells=[pair(m) for m,_,_ in z]
    count=0
    for i,(a,b) in enumerate(cells):
        if not a*b:continue
        for r in {1,2,3}:
            if len({a,b,r})!=2:continue
            for mid in [[(r,r)],[(0,r),(r,0)]]:
                target=mid+[(b,a)]
                count += all(cells[(i+j)%len(cells)]==p for j,p in enumerate(target,1))
    return count

def audit_signal(file):
    """Recount all stored orbits, independently evolve all words through d=4."""
    assert sha256(file.read_bytes()).hexdigest()=='6e28789d7c67579fc6f0980fed525fd8b735da7af993682fbacd859ba143d6d0'
    totals=Counter()
    with ZipFile(file) as a:
        with gzip.GzipFile(fileobj=a.open('Signal_906/scan/orbits.csv.gz')) as f:
            reader=csv.reader(io.TextIOWrapper(f))
            next(reader)
            for word,w,s,conflict,h,ex,exit_t,p23,p46,second,miss in reader:
                assert h==ex and (exit_t=='0')==(conflict=='0')==(p23==second=='1')
                totals[int(s),len(word),h=='0',exit_t=='0']+=int(w)
    rows=[]
    for s,d in product([-1,1],range(2,9)):
        n=sum(totals[s,d,h,x] for h,x in product([True,False],repeat=2))
        assert n==7**d
        if d<=4:
            counts=Counter()
            for word in product('679BDEF',repeat=d):
                z=dense.parse(''.join('09'+c+'6' for c in word))
                clean=True
                for k in range(1,3*d+1):
                    _,z=dense.step(z,s)
                    if k==1:h=H(z)
                    if k==(4 if s==1 else 3):assert len(z)-4*d==h
                    if len(z)!=d*(3 if k*s%3==2 else 4):clean=False
                counts[h==0,clean]+=1
            assert all(counts[h,x]==totals[s,d,h,x] for h,x in product([True,False],repeat=2))
        rows.append(dict(sign=s,d=d,inputs=n,H0_exit=totals[s,d,True,False],
            H0_clean=totals[s,d,True,True],Hpos_exit=totals[s,d,False,False],
            Hpos_clean=totals[s,d,False,True],replayed=int(d<=4)))
    write('signal.csv',rows)

def export_loop(file):
    """Keep only the signs used by the original R test and reference both words."""
    assert sha256(file.read_bytes()).hexdigest()=='4e8a8b7cd7fc5d074c900ced9dfb97cb623f96c94c52246465fa5cb90da1195e'
    rows=[]
    with ZipFile(file) as a:
        for seed,s in product([90600,90601],[1,-1]):
            def read(folder):
                with a.open(f'Elastic_906/loop/{folder}/{seed}_{s}.csv') as f:
                    return {(r['start'],r['mode'],int(r['k'])):r for r in csv.DictReader(io.TextIOWrapper(f)) if r['path']=='out'}
            old,fine=read('data'),read('fine')
            for word,k in product(['7BC','46980'],range(1,17)):
                def sample(data):
                    b=data[word,'both',k]
                    q=data[word,'free',k]
                    return dict(seed=seed,sign=s,start=word,k=k,both=int(float(b['radial_test'])<0),
                        sham=int(-s*float(q['radial_test'])<0),both_word=b['word'])
                r=sample(old)
                assert r==sample(fine)
                rows.append(r)
    write('input.csv',rows)

def step(z,s,swap):
    if s==1:pre,z=dense.step(z,s)
    if swap:
        z=list(z)
        j=next(i for i,(_,a,b) in enumerate(z) if a==0)
        m,a,b=z[j]
        if b is not None:z[j]=(((m&10)>>1)+2*(m&5),a,b)
    if s==-1:pre,z=dense.step(z,s)
    return pre,z

def text(z):
    i=next(i for i,(_,a,b) in enumerate(z) if b==0)
    return ''.join(f'{m:X}' for m,_,_ in z[i:]+z[:i])

def forecast(word,s):
    # Only a visible word and the sign. No hidden A0, seed, time, paired
    # trajectory or future MD decisions. R is a conditional swap at a fixed A.
    z=dense.parse(word)
    n=sum(a is not None for m,a,b in z)
    assert n==3
    q=[[(m,(a-j)%n if a is not None else None,b) for m,a,b in z] for j in range(n)]
    sizes=[]
    for k in range(1,4):
        candidates=[step(u,s,b) for u in q for b in (0,1)]
        q=[u for pre,u in candidates]
        sizes.append(sorted(set(map(len,q))))
    assert len(q)==24
    geom=set()
    for pre,u in candidates:
        splits=''.join(sorted(f'{m:X}' for m,_,_ in pre if m in (3,12)))
        merges=len(pre)+len(splits)-len(u)
        geom.add((splits or '-')+'/'+str(merges))
    return H(z),sizes,'|'.join(sorted(geom))

def rollout(word,s,bits):
    z=dense.parse(word)
    path=[]
    for k,b in enumerate(bits,1):
        _,z=step(z,s,b)
        w=text(z)
        path.append((w,forecast(w,s)))
    return path

def summarise():
    with (HERE/'input.csv').open() as f:data=list(csv.DictReader(f))
    out=[]
    saved={}
    for seed,s,word in product([90600,90601],[1,-1],['7BC','46980']):
        r=[x for x in data if (int(x['seed']),int(x['sign']),x['start'])==(seed,s,word)]
        assert [int(x['k']) for x in r]==list(range(1,17))
        # Complete each isolated pass before any comparison with its partner.
        paths=[rollout(word,s,[int(x[m]) for x in r]) for m in ('both','sham')]
        assert [x[0] for x in paths[0]]==[x['both_word'] for x in r]
        def first(f):
            return next((i for i,(x,y) in enumerate(zip(*paths),1) if f(x[0])!=f(y[0])),None)
        kw,kl=first(str),first(len)
        saved[seed,s,word]=([p[0] for p in paths[0]],[p[0] for p in paths[1]],kl)
        lag=3 if s==1 else 2
        for mode,path in zip(('both','sham'),paths):
            words=[x[0] for x in path]
            if kw:
                w,(h,sizes,geom)=path[kw-1]
                allow=['|'.join(map(str,x)) for x in sizes]
                actual=len(words[kw+2]) if kw+3<=16 else None
            else:
                w=h=geom=actual=None
                allow=[None]*3
            # Score all cuts, not only those identifiable by a paired comparison.
            for i,(_,(_,sizes,_)) in enumerate(path):
                for l,choices in enumerate(sizes,1):
                    if i+l<16:assert len(words[i+l]) in choices
            forced=[i for i,(_,(_,sizes,_)) in enumerate(path[:-3]) if len(sizes[2])==1]
            out.append(dict(seed=seed,sign=s,start=word,mode=mode,word1=words[0],H1=path[0][1][0],
                signal_lag=lag,own_length=len(words[lag]),word_k=kw,length_k=kl,
                word_at_diff=w,H_at_diff=h,allowed1=allow[0],allowed2=allow[1],allowed3=allow[2],
                splits_merges3=geom,actual3=actual,windows=16-lag,
                H_positive=sum(f[0]>0 for _,f in path[:-lag]),
                forced3=len(forced),forced3_changed=sum(len(words[i])!=len(words[i+3]) for i in forced)))
    b0,m0,k0=saved[90600,1,'7BC']
    b1,m1,k1=saved[90601,1,'7BC']
    assert m0==m1 and b0[:12]==b1[:12] and k0 is None and k1==16
    write('paths.csv',out)

if __name__=='__main__':
    if len(sys.argv)==3:
        audit_signal(Path(sys.argv[1]))
        export_loop(Path(sys.argv[2]))
    else:assert len(sys.argv)==1
    summarise()
