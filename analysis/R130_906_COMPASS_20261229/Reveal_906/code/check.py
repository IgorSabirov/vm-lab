"""Independent scan by explicit nonzero transitions, exact two-tick block map, fixed geometry control."""
from pathlib import Path
import sys,csv,itertools
from collections import Counter
from fractions import Fraction as F
root=Path(__file__).resolve().parents[1];sys.path.insert(0,str(root/'inputs/alt'))
from law import Ring,word,norm,rot,gate,check_local
if not __debug__:raise RuntimeError('Run with assertions')
out=Path(sys.argv[1])
def save(file,header,rows):
    with (out/(file+'.csv')).open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split());w.writerows(rows)
def cyc(w):return min(w[i:]+w[:i] for i in range(len(w)))
def high(w):
    if not set(w)<=set('048'):return False
    ii=[i for i,x in enumerate(w)if x!='0']
    return bool(ii) and all((j-i)%2==1 for i,j in zip(ii,ii[1:]+[ii[0]+len(w)]))
def blocks(w):
    assert high(w)
    # Group each adjacent AB before the first inverse step.
    if w[-1]+w[0]=='48':w=w[-1]+w[:-1]
    a=[];i=0
    while i<len(w):
        if w[i]=='0':i+=1;continue
        length=2 if w[i:i+2]=='48'else 1
        a.append((i,w[i:i+length]));i+=length
    parts=[]
    for (i,b),(j,c)in zip(a,a[1:]+[(len(w)+a[0][0],a[0][1])]):
        gap=j-i-len(b)
        z=gap+2*(c[0]=='4')-2*(b[-1]=='4')
        assert z>=0 and z%2==0
        parts.append(('84'if b=='48'else b)+'0'*z)
    return ''.join(parts)
def actual(R,z,d):
    # Compute joint directly. Plus/minus and G have identical singleton behaviour
    # as certified by enumerating all possible local entries below.
    q=R.move(R.geom(z),d) if d>0 else z
    meet=any((m&5)*(m&10) for _,m in q)
    v=iter(R.edges(z,'joint',d))
    y,b=next(v)
    multi=next(v,None)is not None
    if not multi:assert norm(b)==R.D**2
    return meet,multi,y
def test_single():
    check_local()
    rows=[]
    for d,m in itertools.product([1,-1],range(16)):
        p=[dict(gate(m,l,d))for l in ('G','joint','plus','minus')]
        counts=list(map(len,p))
        assert len(set(a>1 for a in counts[1:]))==1
        if counts[1]==1:assert all(x==p[0] for x in p)
        rows.append([d,'%X'%m,*counts])
    save('local','sign in G joint plus minus',rows)
def audit():
    test_single()
    tests=Counter();unique=[];starts=0
    with (out/'all.csv').open()as f:
        for row in csv.DictReader(f):
            w=row['word'];n=len(w);starts+=1
            R=Ring(w)
            if not R.k:continue
            for d,suffix in [(1,'pos'),(-1,'neg')]:
                z=R.start;first=0;fork=0
                for h in range(1,n*(2*n+1)+3):
                    m,f,y=actual(R,z,d)
                    if m and not first:first=h
                    if f:fork=h;break
                    z=y
                tests[n,d]+=h
                assert [first,fork,h]==[int(row[k+'_'+suffix])for k in ('contact','fork','checked')]
                if fork:continue
                assert d<0
                z=R.start
                before=int(not high(word(z)))
                if before:
                    m,f,z=actual(R,z,d)
                    assert not m and not f
                w0=word(z)
                for t in range(20):
                    a=blocks(word(z))
                    for _ in range(2):
                        meet,multi,z=actual(R,z,-1)
                        assert not meet and not multi
                    assert cyc(a)==cyc(word(z)) and high(word(z))
                unique.append([w,before,w0,len(z)])
    assert len(unique)==45 and starts==69904
    save('rays','start skip high_word N_after_20_blocks',unique)
    save('audit','n sign transitions',[[n,d,s]for (n,d),s in sorted(tests.items())])
    print('verified starts, steps, rays',starts,sum(tests.values()),len(unique))
def block_checks():
    agg=[];tail=[];R=Ring('84');z=R.start
    for h in range(421):
        tail.append([h,len(z),word(z)])
        meet,multi,z=actual(R,z,-1)
        assert not meet and not multi
    for k in range(1,21):assert tail[k*(k-1)][1]==2*k
    save('tail','steps N word',tail)
    for n in range(2,10):
        ct=0
        for c in itertools.product('048',repeat=n):
            w=''.join(c)
            if '4'not in w or '8'not in w or not high(w):continue
            R=Ring(w);z=R.start
            for _ in range(2):
                meet,multi,z=actual(R,z,-1)
                assert not meet and not multi
            assert high(word(z)) and cyc(word(z))==cyc(blocks(w))
            ct+=1
        agg.append([n,ct])
    save('blocks','n tested',agg)
    print('high words',sum(x[1] for x in agg))
def more():
    # A longer full G run. Check elementary inverse using the original independently
    # named engine on the displayed trajectories and verify the occupancy control.
    from blocks import Kernel,E
    buf=[];K0=None
    for row in csv.DictReader((out/'examples.csv').open()):
        s=row['start'];t=int(row['t']);d=1 if t>0 else -1
        if abs(t)==1:K=Kernel(len(s),1,'G');p={K.name(s):E}
        p=K.power(p,d)
        assert len(p)==1
        z=next(iter(p))
        assert cyc(word(z))==cyc(row['after'])
    # Fixed geometry. Until a fork, the mask is transported by SQ, period dividing 2n.
    for n in range(1,5):
        counter=Counter()
        for w in itertools.product('0123456789ABCDEF',repeat=n):
            R=Ring(''.join(w))
            if not R.k:continue
            found=[]
            for d in (1,-1):
                z=R.start
                for h in range(1,2*n+1):
                    a=R.move(z,1) if d>0 else z
                    if any(len(gate(m,'joint',d))>1 for _,m in a):
                        counter[d]+=1
                        found.append(True)
                        break
                    z=tuple((u,gate(m,'G',d)[0][0])for u,m in a)
                    if d<0:z=R.move(z,-1)
                else:
                    assert cyc(word(z))==cyc(word(R.start))
                    found.append(False)
            assert found[0]==found[1]
        assert counter[1]==counter[-1]
        buf.append([n,*[counter[d]for d in (1,-1)],16**n-2*4**n+1-counter[1]])
    save('fixed','n fork_pos fork_neg never_both',buf)
audit();block_checks();more()
