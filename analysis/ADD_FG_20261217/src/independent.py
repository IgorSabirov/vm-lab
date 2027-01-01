"""Separate Python trajectory for selected named rings and full replay of matched pair."""
from pathlib import Path
import csv,sys,json,itertools
from collections import Counter
import reference as R
Z=Path(sys.argv[1])
dest=Z/'summary';dest.mkdir(exist_ok=True)
def folder(k):return Z/('read2' if (Z/'read2'/k).is_dir() else 'read')/k
def end_atom(u,b):
    while u[0]!='atom':
        u=u[b if u[0]=='v' else 1]
    return u[1]
def moments(x,n):
    h=Counter(end_atom(u,1) for u,v in x); g=Counter(end_atom(u,2) for u,v in x)
    return (len(x),sum(i*i for i in h.values()),sum(i*i for i in g.values()),n-len(h),n-len(g),sum(c.bit_count()**2 for u,c in x))
def snap(x):
    return tuple((a,s) for a,s in x)
def simulate(row,ray):
    id,law,w,T,_=row
    x=R.named([int(c,16) for c in w])
    eps=(1,-1) if law=='X' else (1,)
    inv=(law in 'CD') if law in 'BC' or ray==1 else (law in 'AX')
    if ray<0:x=R.interact(x,eps)
    for t in range(int(T)+1):
        yield moments(x,len(w))
        x=R.transport(R.interact(x,eps),len(eps),inv)
        if law in 'BC':x=R.swap_bits(x)
def chk(k,nmax,tmax):
    seeds={r[0]:r for r in map(str.split,open('seeds/'+k+'.txt')) if len(r[2])<=nmax}
    samples=0; last=None; rays=0
    with (folder(k)/'heights.csv').open() as f:
        for r in csv.reader(itertools.islice(f,1,None)):
            if r[0] not in seeds or int(r[2])>tmax:continue
            if (r[0],r[1])!=last:
                last=(r[0],r[1]);g=simulate(seeds[r[0]],int(r[1]));rays+=1
            h=next(g)
            assert h==tuple(map(int,r[3:9])),(last,r[:9],h)
            samples+=1
    assert rays==2*len(seeds)
    return dict(block=k,inputs=len(seeds),max_t=tmax,frames=samples)
def follow(w,length):
    # no tree implementation, no C++ merge routine, labels by initial site and bit
    state=[tuple((j,k) if (int(v,16)>>k)&1 else None for k in range(4)) for j,v in enumerate(w)]
    def code(a):return sum(1<<i for i,v in enumerate(a) if v is not None)
    def put(*items):
        h=[None]*4
        for tag in items:h[tag[1]]=tag
        return tuple(h)
    for t in range(length+1):
        N=len(state); codes=list(map(code,state))
        starts={i for i in range(N) if (codes[i],codes[(i+1)%N]) in [(1,2),(8,4)]}
        ends={(i+1)%N for i in starts}
        L=[]; obs=[]
        for i,x in enumerate(state):
            if i in ends: continue
            if i in starts:
                y=state[(i+1)%N];item=put(*(k for k in x+y if k is not None))
                L.append(item); obs.append((-code(item),item))
            elif codes[i] in (3,12):
                left,right=(0,1) if codes[i]==3 else (3,2)
                L.extend([put(x[left]),put(x[right])]);obs.append((codes[i],x))
            else:L.append(x)
        yield t,N,''.join(format(k,'x') for k in codes),obs
        state=[(y[0],x[1],y[2],x[3]) for x,y in zip(L,L[1:]+L[:1])]
def replay():
    seeds={r[0]:r[2] for r in map(str.split,open('seeds/moreMatch.txt'))}
    raw=Counter()
    with (folder('moreMatch')/'events.csv').open() as f:
        for r in csv.DictReader(f):
            if int(r['ray'])>0:raw[r['case'],int(r['t']),int(r['kind']),int(r['tag1']),int(r['tag2'])]+=1
    ours=Counter()
    with (dest/'match_trace.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n');out.writerow(['id','t','N','word','events_by_initial_sites'])
        for key,w in seeds.items():
            tag={(j,k):v+1 for v,(j,k) in enumerate((j,k) for j,c in enumerate(w) for k in range(4) if (int(c,16)>>k)&1)}
            for t,n,word,ev in follow(w,64):
                fields=[]
                for kind,pair in ev:
                    a,b=sorted(tag[c] for c in pair if c is not None)
                    ours[key,t,kind,a,b]+=1
                    fields.append(str(kind)+'@'+'+'.join(str(c[0]) for c in pair if c is not None))
                if key in ('test6','test7'):out.writerow([key,t,n,word,' '.join(fields)])
    assert ours==raw
    return sum(raw.values())
tests=[chk('enumX',3,8),chk('enum',3,8),chk('moreMatch',10,12),chk('r131',24,24)]
res=dict(name_check=tests,matched_events=replay())
print(res);(dest/'python.json').write_text(json.dumps(res,indent=2)+'\n')
