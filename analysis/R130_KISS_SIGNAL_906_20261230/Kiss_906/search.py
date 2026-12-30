"""Exploratory anchor search. Only proposes candidate blocks. The proof re-evaluates every candidate."""
from collections import defaultdict
from pathlib import Path
import sys,itertools,json,multiprocessing
sys.path.insert(0,str(Path(__file__).resolve().parent/'source'))
import induct as D

def hunt(w,s,lim):
    D.setlaw('G')
    p,x=D.start(w,s)
    seen=defaultdict(list);series=[];t=0
    for i in range(lim):
        n,pos,col=x
        key=(col,tuple(sorted(range(len(pos)),key=pos.__getitem__)),tuple((u,v,d) for u,a in enumerate(pos[:p]) for v,b in enumerate(pos[p:]) if (d:=(a-b)%n)<2))
        seq=seen[key]
        for j in reversed(seq[-16:]):
            t1,z1=series[j]
            if x==z1:return dict(word=w,sign=s,anchor=t1,state=z1,p=p,bounded_period=t-t1,kappa='0')
            l=2*j-i
            if l<0:continue
            t0,z0=series[l]
            if n<=z1[0] or n+z0[0]!=2*z1[0] or z0[2]!=col:continue
            if any(a+b!=2*c for a,b,c in zip(pos,z0[1],z1[1])):continue
            try:cert=D.prove(z0,z1,i-j,p,s)
            except AssertionError: continue
            return dict(word=w,sign=s,anchor=t0,state=z0,p=p,**cert)
        seq.append(i);series.append((t,x))
        dt,x,_=D.tick(x,p,s);t+=dt
    return dict(word=w,sign=s,checked_blocks=lim)

def run(arg):
    w,s,lim=arg
    d=hunt(w,s,lim)
    print(w,s,d.get('anchor'),d.get('period_blocks'),d.get('kappa'),flush=True)
    return d

def family():
    masks='3679BCDEF'
    words=['0'+a+'F'+b for a,b in itertools.product(masks,repeat=2)]+['0'+a+c+b for (a,b),c in itertools.product(('69','96'),masks[:-1])]
    return list(itertools.product(words,[1,-1]))

if __name__=='__main__':
    bound=int(sys.argv[1])
    with multiprocessing.Pool(4) as pool:
        a=pool.map(run,[(w,s,bound) for w,s in family()],chunksize=1)
    json.dump(a,open(sys.argv[2],'w'))
