"""R130 exact named updates. CPU only. Each process runs one trajectory and its inverse."""
import sys,csv,json,hashlib,random,time,resource,itertools
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"inputs"))
import r130_reference as r
import arrighi_radiation as v
def seed_data(key,lanes):
    if key in ['A','B']:return bytes(map(int,v.WORDS[key]))
    n=int(key)
    rng=random.Random(260617+17*n+lanes)
    return bytes(rng.randrange(4**lanes) for _ in range(n))
def inverse(k,x,back=False):
    if k=='X':return (r.backward if back else r.forward)(x,(1,-1))
    if k=='A':return (r.backward if back else r.forward)(x)
    if back:
        if k in 'BC':x=r.swap_bits(x)
        return r.interact(r.transport(x,inverse=k in 'AB'))
    y=r.transport(r.interact(x),inverse=k in 'CD')
    return r.swap_bits(y) if k in 'BC' else y
def edge_a(x):
    # Independent map from old bonds with insertions/deletions.
    z=bytearray()
    for a,b in zip(x,x[1:]+x[:1]):
        if a==3:z.append(0)
        if a!=1 or b!=2:z.append((a&2)|(b&1))
    return bytes(z)
def project(x,k):
    if k=='A':return edge_a(x)
    z=v.merge_split(tuple(x))
    if k=='X':return bytes(v.transport(z))
    if k=='B':return bytes((a>>1)|((b&1)<<1) for a,b in zip(z,z[1:]+z[:1]))
    if k=='C':return bytes((b>>1)|((a&1)<<1) for a,b in zip(z,z[1:]+z[:1]))
    return bytes((a&1)|(b&2) for a,b in zip(z,z[1:]+z[:1]))
def rank(x):
    # Fast implementation of previous scalar as an ordered pair (i,-d).
    n=len(x);y=x+x
    M=x.count(b'\1\2')+int(x[-1]==1 and x[0]==2)
    if M:
        g=n;left=y.rfind(b'\2',0,n);left=max(left,y.rfind(b'\3',0,n))
        # Nearest incoming B to left; nearest A to right, circular scan.
        p=left-n
        for i in range(n):
            if x[i]==1 and y[i+1]==2:g=min(g,i-p-1)
            if x[i]&2:p=i
        p=next(j for j in range(1,n+2) if y[j]&1)+n if n>=2 else n
        for i in range(n-1,-1,-1):
            if x[i]==1 and y[i+1]==2:g=min(g,p-i-2)
            if y[i+1]&1:p=i+1
        return -M,-g
    if 3 in x:return n,0
    b=x.rfind(b'\2')-n;d=n
    for i,c in enumerate(x):
        if c==2:b=i
        elif c==1:d=min(d,i-b)
    return n,-d
def main(out,k,key,nsteps):
    t0=time.perf_counter()
    lanes=2 if k=='X' else 1
    seed=seed_data(key,lanes)
    label=f'{k}_{key}_{nsteps}'
    x0=r.named(seed);x=x0
    pts=[];total=0;longest=0;fwd=0;proj=0;back=0;matched=0;rs=0;prev=None
    with (out/(label+'.csv')).open('w',newline='') as f:
        w=csv.writer(f);w.writerow('step L split merge rank_i rank_neg_gap sha256_in_index_order'.split())
        for t in range(nsteps+1):
            z=bytes(r.word(x));L=len(z);longest=max(L,longest)
            if t==0 or t==nsteps or t in (1,2,4,8,16,32,64,128,256,512):pts.append((t,L))
            split=z.count(3);merge=z.count(b'\1\2')+int(z[0]==2 and z[-1]==1)
            if lanes==2:
                split+=z.count(12);merge+=z.count(b'\10\4')+int(z[0]==4 and z[-1]==8)
            pair=rank(z) if k=='A' else ('','')
            if prev is not None and k=='A':
                assert pair>prev,(t,pair,prev)
                rs+=1
            prev=pair
            w.writerow([t,L,split,merge,*pair,hashlib.sha256(z).hexdigest()])
            if t==nsteps:break
            t1=time.perf_counter();x=inverse(k,x);fwd+=time.perf_counter()-t1
            assert len(x)==L+split-merge
            t1=time.perf_counter();p=project(z,k);zz=bytes(r.word(x));proj+=time.perf_counter()-t1
            assert len(p)==len(zz) and zz in p+p
            total+=L;matched+=1
    for t in range(nsteps):
        t1=time.perf_counter();x=inverse(k,x,True);back+=time.perf_counter()-t1
    assert r.equal(x,x0) and len(x)==len(x0)
    data=dict(run=label,law=k,L0=len(seed),steps=nsteps,seed_hex=seed.hex(),Lend=L,max_L=longest,
              forward_visits=total,word_crosschecks=matched,rank_comparisons=rs,restored_named=True,
              seconds_forward=fwd,seconds_backward=back,seconds_projection=proj,seconds_total=time.perf_counter()-t0,
              rss_kib_linux=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,points=pts)
    (out/(label+'.json')).write_text(json.dumps(data,indent=2)+'\n')
    print({p:d for p,d in data.items() if p not in ('seed_hex','points')})
if __name__=='__main__':main(Path(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]))
