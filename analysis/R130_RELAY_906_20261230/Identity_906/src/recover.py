"""Given only a centred chronological log. See README for the domain promise."""
from center import *
import subprocess,json
K=77
def solve(exe,log):
    R=len(log)//2
    if R<K or 2*R!=len(log):raise ValueError('need 2R columns with R >= 77')
    cum=[0]
    for d,y,e in log:cum.append(cum[-1]+d)
    x=min(range(K,2*R-K+1),key=lambda i:(cum[i],abs(i-R),i))
    raw=''.join('%d %d %d\n'%tuple(row)for row in log[x-K:x+K])
    lines=subprocess.check_output([exe],input=raw,text=True).splitlines()
    if len(lines)!=1:raise ValueError(('ambiguous compact state',len(lines)))
    w,b=lines[0].split()
    z=labels(w,0,int(b))
    for i in range(1,97):
        _,z=dense.step(z,1)
        if canonical(z)==canonical(labels(w,0,int(b))):raise ValueError('short periodic return')
    z=labels(w,0,int(b))
    L=[v-cum[x]+len(z)for v in cum]
    center=z if x==R else None
    for s in (1,-1):
        u=z
        for i in range(x,2*R)if s>0 else range(x-1,-1,-1):
            _,v=dense.step(u,s)
            state=u if s>0 else v
            if at(state)!=tuple(log[i])or len(state)!=L[i]:
                raise ValueError('inconsistent readout')
            u=v
            if i+(s==1)==R:center=u
    assert center and len(center)==L[R]
    nearest=min((j for j,k in enumerate(L)if k<=6),key=lambda j:(abs(j-R),j))
    c=canonical(center)
    result={'word_at_anchor':w,'offset_at_anchor':int(b),'anchor':x-R,'phase':R-nearest,'N':L[R],
        'positions':[next(k for k,t in enumerate(c)if t[q]==a)for q in (1,2)for a in range(3)],
        'colours':[next(verify.decode(t[0])[q-1]for t in c if t[q]==a)for q in (1,2)for a in range(3)]}
    return result
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('python3 -B src/recover.py /path/to/matcher input.txt')
    values=[tuple(map(int,s.split()))for s in open(sys.argv[2])if s.strip()]
    print(json.dumps(solve(sys.argv[1],values)))
