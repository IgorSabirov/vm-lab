"""Reflected pairs, the local interface and the ambiguity on 7 and B."""
import json,sys,itertools
from pathlib import Path
here=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(here/'inputs/Horizon/Horizon906/src'))
sys.path.insert(0,str(here/'charges'))
import rings as R
from classify import parity, counts, cat
if not __debug__: raise RuntimeError("Enable assertions")
def P(w):return tuple(x&~((x&3)<<2) for x in w)
def mirror(w):return tuple(R.mir(w[-i]) for i in range(len(w)))
def charges(w):return list(counts(w))+[parity(w)]
def peek(g,w,s,skip=False):
    if s==1:
        d=R.D(w,1)
        hits=sum(x!=y for x,y in zip(w,d))
        h,v=(g,d) if skip else R.I(g,d)
        nxt=(R.L(R.Q(h),1,'G'),R.Q(v))
    else:
        h,v=R.Q(R.L(g,-1,'G'),-1),R.Q(w,-1)
        h,v=(h,v) if skip else R.I(h,v)
        d=R.D(v,-1)
        hits=sum(x!=y for x,y in zip(v,d))
        nxt=(h,d)
    if not skip:
        assert nxt==R.step((g,w),s)
        assert R.canonical(R.step(tuple(map(mirror,(g,w))),s))==R.canonical(tuple(map(mirror,nxt)))
    return nxt,hits
def reflected():
    assert R.out(mirror(R.read('0393')))=='0363'
    assert R.out(mirror(R.read('C23B')))=='C731'
    out={}
    for gs in ('C23B','C731','C333','FFFF'):
        traces={}
        for s in (1,-1):
            t=[]
            for ws in ('0393','0363'):
                z=R.read(gs),R.read(ws)
                row=[len(z[0])]
                for i in range(12):
                    z,_=peek(*z,s)
                    row.append(len(z[0]))
                t.append(row)
            if gs in ('C333','FFFF'):assert t[0]==t[1]
            traces[str(s)]=t
        out[gs]=traces
    assert all(out['C23B'][s]==out['C731'][s][::-1] for s in ('1','-1'))
    return out
def local():
    ans={}
    for s,k,last,exp,expectskip in [(1,13,29,[3,0,0,2],3),(-1,36,65,[3,1,1,2],1)]:
        rows={}
        for u,v in itertools.product((0,1),repeat=2):
            name=str(u)+str(v)
            word=R.read(''.join(('368','3A8')[i] for i in [u,v,0]))
            g=R.read('F'*9)
            trace={}
            for skip in ([0,k] if u==v==1 else [0]):
                orig=(g,word)
                proj=(g,P(word))
                tape=[]
                for t in range(1,last+1):
                    old=len(orig[0])
                    orig,hits=peek(*orig,s,skip==t)
                    proj,pHits=peek(*proj,s,skip==t)
                    assert (orig[0],P(orig[1]),hits)==(*proj,pHits)
                    tape.append([s*t,len(orig[0]),hits])
                    if t==k and skip==0 and name=='11':assert len(orig[0])==old+1
                trace[str(skip)]=tape
            if u==v==1:
                assert trace[str(k)][-1][2]==expectskip
                assert all(x[2]==y[2] for x,y in zip(trace['0'][:-1],trace[str(k)][:-1]))
            rows[name]=dict(word=R.out(word),charges=charges(word),projection=R.out(P(word)),projected_charges=charges(P(word)),trace=trace)
        assert [r['trace']['0'][-1][-1] for r in rows.values()]==exp
        ans[str(s)]=rows
    return ans
def ambiguity():
    # Alternative involutive transposition of 7,B at a nonzero sensor.
    def flipped(w,s):
        d=R.D(w,s)
        return tuple(12^x if x in (7,11) and cat(w[i-1])!=cat(w[(i+1)%len(w)]) else x for i,x in enumerate(d))
    ex=[]
    for n in range(1,5):
        c=0
        for w in itertools.product(range(16), repeat=n):
            d=flipped(w,1)
            assert flipped(d,-1)==w
            f=R.Q(d)
            ref=R.Q(R.D(w,1))
            assert P(f)==P(ref) and charges(f)==charges(ref)
            c+=f!=ref
        ex.append([n,c])
    w=R.read('370')
    f=R.Q(flipped(w,1))
    ref=R.Q(R.D(w,1))
    return dict(word='370',original=R.out(ref),alternative=R.out(f),projected=R.out(P(f)),different_steps=ex)
print(json.dumps(dict(charge_columns=['M','C','R','H','Pi'],mirror=reflected(),ambiguity=ambiguity(),local_trace_columns=['t','length','changed_symbols_in_D'],local=local()),indent=2))
