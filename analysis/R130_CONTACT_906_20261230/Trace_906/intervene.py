"""Split the run once at the first permitted W. Compare subsequent autonomous evolution."""
import sys,csv,hashlib,itertools
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'loop'))
import loop as L
from sim import MD,init,wrap,origin,other
import dense
assert __debug__ and dense.law=='G'
def guard():
    check=ROOT/'FIXED.sha256'
    assert hashlib.sha256(check.read_bytes()).hexdigest()=='9c77228218001e6139dcc4574fa054917da8f2305b313049f8ab131c64949947'
    for row in check.read_text().splitlines():
        h,f=row.split();assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h
def save(path,fields,rows):
    with path.open('w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(fields.split());w.writerows(rows)
def free(md,z,x,v,s):
    return dense.step(z,s)[1],*L.free(md,x,v,s)[:2]
def obs(z,r):
    return [L.text(z),len(z),r[0],r[3],r[4]]
def first(x,y,j):return next((k for k,(p,q)in enumerate(zip(x,y,strict=True),1)if p[j]!=q[j]),None)
def run(md,seed,s):
    z=dense.parse('014528A');x,v=init(seed,1,1);prefix=[];fork=None;effects=[]
    for k in range(1,17):
        if s>0:z,x,v=free(md,z,x,v,s)
        old=v.copy()
        z,v,r=L.linked(z,x,v,s,1,1)
        if r[0]:
            fork=k
            errp=np.max(abs(v.sum(0)-old.sum(0)));errk=abs(np.sum(v*v)-np.sum(old*old))/2
            changed=np.flatnonzero(np.any(v!=old,axis=1))
            assert set(changed)=={origin,other}and max(errp,errk)<1e-10
            effects=[L.text(z),r[3],r[4],np.max(abs(v-old)),errp,errk]
            break
        if s<0:z,x,v=free(md,z,x,v,s)
        prefix.append(obs(z,r))
    series={}
    for read in (1,0):
        for keep in (1,0):
            # Both arms have exactly the SAME labelled ring z and coordinates x at the fork.
            # The immediate R has already been computed just once. Erase W in the second arm.
            u=z.copy();a=x.copy();b=v.copy()
            seq=prefix.copy()
            if fork:
                if not keep:b[[origin,other]]=old[[origin,other]]
                assert keep or np.array_equal(b,old)
                if s<0:u,a,b=free(md,u,a,b,s)
                seq.append(obs(u,r))
                for k in range(fork+1,17):
                    u,a,b,q=L.tick(md,u,a,b,s,1,read)
                    seq.append([q[0],q[1],q[4],q[7],q[8]])
            assert len(seq)==16
            series[read,keep]=seq
    # Independent uninterrupted full run using the original top-level tick.
    u=dense.parse('014528A');a,b=init(seed,1,1)
    for k in range(16):
        u,a,b,q=L.tick(md,u,a,b,s,1,1)
        assert series[1,1][k]==[q[0],q[1],q[4],q[7],q[8]]
    for read in (1,0):
        aa,bb=series[read,1],series[read,0]
        if not read:
            assert all(t[:4]==u[:4]for t,u in zip(aa,bb))
            continue
        word=first(aa,bb,0);size=first(aa,bb,1)
        assert word==first(aa,bb,3)
        if word:assert word>fork and aa[word-1][2]==bb[word-1][2]==1 and aa[word-1][4]*bb[word-1][4]<0
        if size:assert word and (size-word>=(2 if s>0 else 0))
        stat=[seed,s,fork,*(effects or [None]*6),word,size,
              aa[word-1][4] if word else '',bb[word-1][4]if word else '',
              aa[size-1][1] if size else '',bb[size-1][1]if size else '',
              first(series[0,1],series[0,0],0),first(series[0,1],series[0,0],1)]
    return stat,[[seed,s,read,keep,k,*q]for (read,keep),seq in series.items()for k,q in enumerate(seq,1)]
def main(seed):
    guard()
    for rate in (1024,2048):
        folder=ROOT/'trials'/str(rate);folder.mkdir(exist_ok=True,parents=True)
        md=MD(1/rate);rows=[];data=[]
        for s in [1,-1]:
            stats,traces=run(md,seed,s);rows.append(stats);data.extend(traces)
        md.close()
        save(folder/f'{seed}.csv','seed sign fork common_word common_swap common_test delta_v max_dp abs_dK first_word first_length test_keep test_erase len_keep len_erase no_read_word no_read_length',rows)
        save(folder/f'paths_{seed}.csv','seed sign future_read keep k word length active swap radial_test',data)
        print('OK',seed,rate,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
