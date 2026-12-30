"""No atom data. Enumerate unlabelled rings cut only for encoding. Verify QI by two implementations."""
from pathlib import Path
import sys,os,csv,json,itertools
from collections import Counter
here=Path(__file__).resolve().parent
os.chdir(here)
sys.path.insert(0,str(here.parent/'traces'/'loop'))
import dense,arrighi_radiation as ar,escape
dense.law='G'
def fmt(w):return ''.join('%X'%i for i in w)
def colors(p):
    for q in itertools.product((1,4,5),repeat=6):
        g=iter(q)
        w=tuple(((next(g) if m&5 else 0) | (2*next(g) if m&10 else 0))for m in map(lambda a:int(a,16),p))
        yield fmt(w)
def sources():
    yield 'perm', ['0'+''.join(p) for p in itertools.permutations('14528A')]
    for w in ['7BC','46980']: yield 'colors'+w,list(colors(w))
    yield 'AB',list(ar.WORDS.values())
def can(z):
    i=next(k for k,(_,_,b) in enumerate(z) if b==0)
    return tuple(z[i:]+z[:i])
def step(z,s,F):
    if F=='G':return dense.step(z,s)[1]
    out=dense.Q(dense.I(z),1) if s==1 else dense.I(dense.Q(z,-1))
    w=tuple(m for m,a,b in z)
    v=tuple(m for m,a,b in out)
    if s==1: assert ar.cyclic(v)==ar.cyclic(ar.transport(ar.merge_split(w)))
    else: assert ar.cyclic(w)==ar.cyclic(ar.transport(ar.merge_split(v)))
    return out
def both(word,F):
    ini=dense.parse(word)
    branches=[]
    for s in (1,-1):
        hist=[can(ini)];z=ini
        for _ in range(16):
            z=step(z,s,F)
            hist.append(can(z))
        for k in reversed(range(16)):
            z=step(z,-s,F)
            assert can(z)==hist[k]
        branches.append([ar.cyclic(tuple(m for m,a,b in u)) for u in hist])
    f,b=branches
    mismatch=lambda h:next((i for i in range(1,17) if h(f[i])!=h(b[i])),0)
    return dict(plus=fmt(f[1]),minus=fmt(b[1]),different=int(f[1]!=b[1]),
            length_step1=int(len(f[1])!=len(b[1])),first_length=mismatch(len),
            first_word=mismatch(tuple),period_le2=int(f[1]==b[1]))
def main():
    rows=[];counts=[]
    for group,seq in sources():
        assert len(seq)==len(set(seq))=={'perm':720,'AB':2}.get(group,729)
        for F in ['QI','G']:
            r=[dict(group=group,law=F,word=word,**both(word,F))for word in seq]
            assert all(x['first_word']==x['different'] for x in r)
            rows+=r
            counts.append(dict(group=group,law=F,starts=len(r),**{key:sum(bool(x[key]) for x in r)for key in ['different','length_step1','first_length','period_le2']}))
    outputs=[]
    for name,word in ar.WORDS.items():
        for j in range(24):
            for s in [1,-1]:
                ini=tuple(map(int,word[j:]+word[:j]))
                d,states,tape=escape.solve(ini,s)
                z=states[-1]
                for k in reversed(range(len(tape))):
                    z=escape.undo_open(z,*tape[k],k%2==0,s)
                    assert z==states[k]
                outputs.append(dict(ring=name,cut=j,sign=s,**d,steps=len(tape),tape=' '.join(fmt(x) for x in tape)))
    for fn,table in [('rings',rows),('counts',counts),('emission',outputs)]:
        with open(fn+'.csv','w')as o:
            c=csv.DictWriter(o,fieldnames=table[0],lineterminator='\n');c.writeheader();c.writerows(table)
    for name,s in itertools.product(ar.WORDS,[1,-1]):
        r=[x for x in outputs if x['ring']==name and x['sign']==s]
        print(name,s,len(r),sum(x['E'] for x in r),sum(x['steps']for x in r))
if __name__=='__main__':main()
