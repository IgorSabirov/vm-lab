#!/usr/bin/env python3
"""Census of XOR records using one labelled trajectory per unlabelled physical word."""
import csv,sys,itertools,json,math
from pathlib import Path
from functools import lru_cache
import dense
from collections import Counter,defaultdict
dense.law='G'
root=Path(__file__).resolve().parent
dest=Path(sys.argv[1]) if len(sys.argv)>1 else root
dest.mkdir(exist_ok=True,parents=True)
def rot(w,k):return w[k:]+w[:k]
def canon(w):return min(rot(w,k) for k in range(len(w)))
def anchor(x):return rot(x,next(k for k,(_,i,_) in enumerate(x) if i==0))
@lru_cache(None)
def mirror(w):return canon(''.join('%X'%(((v&5)<<1)+((v&10)>>1)) for v in map(lambda m:int(m,16),reversed(w))))
occ=''.join(str(int(bool(v&5))+2*bool(v&10)) for v in range(16))
def geom(w):return ''.join(occ[int(m,16)] for m in w)
def period(w):
    p=(w+w).find(w,1)
    assert p>0 and len(w)%p==0
    return w[:p]
def table(fn,keys,t):
    with (dest/fn).open('w',newline='') as h:
        r=csv.writer(h,lineterminator='\n');r.writerow(keys.split());r.writerows(t)
def run(w,p):
    z=dense.parse(w)
    init=anchor(z)
    traj=[]
    for t in range(p):
        e=0;y=0;q=0
        for k,(m,a,b) in enumerate(z):
            if m==7:q=1
            if a!=None and b!=None:
                if m&4 and m&2:y|=1<<a
                if m!=12:e|=1<<(a*3+b)
            if m==8 and z[(k+1)%len(z)][0]==4:
                e|=1<<(3*z[(k+1)%len(z)][1]+b)
        n=len(z)
        _,z=dense.step(z,1)
        assert (anchor(z)==init)==(t+1==p)
        traj.append((4*(3+len(z)-n),y,q,e))
    return traj
def main():
    data=list(csv.DictReader((root/'periodic.csv').open()))
    assert len(data)==len(set(row['word']for row in data))==24198
    groups=defaultdict(list);periods=Counter()
    for row in data:
        w=row['word'];p=int(row['period']); assert canon(w)==w and 0<p<=160
        traj=run(w,p)
        X=geom(w)
        assert X.count('1')+X.count('3')==X.count('2')+X.count('3')==3
        phase=canon(X);pos=0;seen=set()
        for k,letter in enumerate(X):
            if letter not in '13':continue
            word=rot(w,k)
            a=pos;pos+=1
            if word in seen:continue
            seen.add(word)
            B0=sum(v in '23'for v in X[:k])%3
            records=set()
            for b in range(3):
                j=(B0+2-b)%3
                seq=period(bytes(d+2*((Y>>((a+2)%3))&1)+(q^((E>>(3*a+j))&1)) for d,Y,q,E in traj))
                groups[seq].append((word,b,p,w,phase))
                records.add(seq)
            assert len(records)==3
        periods[len(seen)]+=1
    full=sum(map(len,groups.values()));singles=sum(len(v)==1 for v in groups.values())
    ref=next(r for r in csv.DictReader((root/'reference.csv').open()) if r['third']=='XOR')
    assert (full,len(groups),singles,full-singles)==tuple(map(int,(ref[k]for k in ('states','classes','unique','nonunique'))))
    print(full,len(groups),singles,periods,flush=True)
    rows=[];cl=[];by=defaultdict(Counter);pairs=Counter();example={};test={}
    for rec,V in sorted(groups.items()):
        if len(V)==1:continue
        gid=len(cl)+1
        V.sort();W=Counter(v[3] for v in V)
        M={v[4]for v in V}
        assert len(set(v[0]for v in V))==len(V)
        kind='geometry' if len(M)>1 else 'colour' if len(W)>1 else 'gauge'
        fixed=len({geom(v[0])for v in V})
        mix=len(W)>1 and max(W.values())>1
        mir={v for v in W if mirror(v)!=v and mirror(v)in W}
        mg={v for v in M if mirror(v)!=v and mirror(v)in M}
        rows.extend((gid,*v,kind)for v in V)
        cl.append((gid,kind,len(V),len(W),len(M),fixed,int(mix),len(mir)//2,len(mg)//2,rec.hex()))
        c=by[kind]
        c['classes']+=1;c['starts']+=len(V)
        for name,flag in [('mixed',mix),('fixed_distinct',fixed>1),('has_mirror',bool(mir)),('has_mirror_geom',bool(mg)),('only_mirror',len(mir)==len(W)==2),('only_mirror_geom',len(mg)==len(M)==2)]:
            c[name+'_classes']+=int(flag)
            c[name+'_starts']+=len(V)*int(flag)
        c['with_distinct_mirror']+=sum(W[u]for u in mir)
        c['with_distinct_mirror_geom']+=sum(u[4] in mg for u in V)
        c['with_gauge_mate']+=sum(n for n in W.values()if n>1)
        Msize=Counter(u[4] for u in V)
        c['with_colour_mate']+=sum(W[u[3]]<Msize[u[4]] for u in V)
        if kind not in example or len(V)<len(example[kind][1]):example[kind]=(gid,V)
        if any(v[0] in ('121020012','121200102')for v in V):test[gid]=V
        # Nonexclusive mirrors are recorded separately from the three disjoint pair types.
        choose=lambda x:(x*(x-1))//2
        gauge=sum(map(choose,W.values()))
        samegeom=sum(map(choose,Msize.values()))
        pairs['gauge']+=gauge
        pairs['colour']+=samegeom-gauge
        pairs['geometry']+=choose(len(V))-samegeom
        for u in sorted(mir):
            if u<mirror(u):
                ty='colour' if canon(geom(u))==canon(geom(mirror(u))) else 'geometry'
                pairs[ty+'_mirror']+=W[u]*W[mirror(u)]
        pairs['geometry_mirror_geom']+=sum(Msize[u]*Msize[mirror(u)] for u in mg if u<mirror(u))
    table('ambiguous.csv','group_id word b period physical geometry kind',rows)
    table('classes.csv','group_id kind size physical_count geometry_count anchored_geometry_count mixed mirror_pairs_physical mirror_pairs_geometry code_hex',cl)
    assert sum(c['fixed_distinct_starts']for c in by.values())==int(ref['nonunique_position'])
    result=dict(physical=len(data),labelled=full,records=len(groups),unique=singles,ambiguous=full-singles,classes=len(cl),by_kind=by,all_pairs=pairs,examples=example,witness=test)
    (dest/'counts.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result,indent=2,sort_keys=True))
if __name__=='__main__':main()
