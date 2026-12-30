"""Echo protocol. Run from base using python -B ../echo.py."""
import csv,sys,os,json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product
sys.path.insert(0,os.getcwd())
from color24 import Named, WORDS, E, DEN, step, flags, norm, conj
OUT=Path('../results')
import color24 as c24
from functools import lru_cache
Q='solo'
R='minus'
H=8

def ref(path,isfull):
    with open(path) as f:
        return {(r['word'] if isfull else r['motif'],int(r.get('cut',0)),int(r['sign']),r['law'],int(r['j'])):F(r['p'])for r in csv.DictReader(f) if r['law']in [Q,R]}
REF={**ref('out/color.csv',False),**ref('out/color24.csv',True)}
def check_conj(a,b):
    assert len(a)==len(b) and all(b[z]==conj(v)for z,v in a.items())

def solve(job):
    w,i,d=job
    small=len(w)==4
    r=Named(w if small else WORDS[w],i)
    h=int(d==-1)
    def push(state,law,t):
        p=step(r,state,None,law,d)[0]
        assert sum(map(norm,p.values()))==DEN**(2*t)
        return p
    def read(state,n):
        return F(sum(norm(v)for z,v in state.items() if flags(z[1])[2]),DEN**(2*n))
    # The reverse single-step read at pre-I is equivalent to the same
    # activity flag just after I, since I involutively swaps split/merge.
    pure={Q:[{r.init:E}],R:[{r.init:E}]}
    base={}
    for n in range(H+h+1):
        for law in (Q,R):
            if n:pure[law].append(push(pure[law][-1],law,n))
            if n>=h:
                value=read(pure[law][-1],n)
                assert value==REF[w,i,d,law,n-h]
                base[law,n-h]=value
        if small:check_conj(pure[Q][-1],pure[R][-1])
    rows=[]
    for j in range(1,H):
        u=pure[Q][j]
        if small:v=pure[R][j]
        for n in range(j+1,H+h+1):
            last=u
            u=push(u,R,n)
            if small:
                v=push(v,Q,n)
                check_conj(u,v)
            k=n-j-h
            if not k:continue
            e=read(u,n)
            fixed=read(push(last,Q,n),n) if h else e
            z=read(v,n) if small else ''
            if small:assert z==e
            b=base[Q,n-h]
            rows.append((w,i,d,j,k,e,b,base[R,n-h],fixed,z,e-b,fixed-b))
    assert len(rows)==28
    return rows

def summary(rows,word,sign):
    rr=[r for r in rows if r[2]==sign and (word is None or r[0]==word)]
    def cnt(col):
        a=[r for r in rr if r[col]]
        def witness(z):return list(map(str,z[:9])) if z else None
        return dict(nonzero=len(a),mean_signed=str(sum(r[col] for r in rr)/len(rr)),mean_absolute=str(sum(abs(r[col]) for r in rr)/len(rr)),
            first=witness(min(a,key=lambda r:(r[3]+r[4],r[3],r[0],r[1]),default=None)),
            max_abs=str(max(abs(r[col])for r in rr)),argmax=witness(max(a,key=lambda r:abs(r[col]),default=None)))
    return dict(total=len(rr),difference=cnt(10),fixed_readout=cnt(11),pure_diff=sum(r[6]!=r[7]for r in rr),readout_diff=sum(r[5]!=r[8]for r in rr))

# The two new interfaces are complex conjugates of the entire direct
# operation with respectively S or C on the uncontrolled environment.
P='phase'
G='env'
original=c24.rule
@lru_cache(None)
def extended(m,law,d):
    if law in (Q,R):return original(m,law,d)
    assert law in (P,G)
    paired=Q if law==P else R
    return tuple((k,conj(z))for k,z in original(m,paired,d))

def verify_extensions():
    for d in (-1,1):
        for m in range(64):
            if (m&16 and not m&5)or(m&32 and not m&10):continue
            for l,b in ((P,Q),(G,R)):
                x=dict(extended(m,l,d)); z=dict(original(m,b,d))
                assert x=={n:conj(a)for n,a in z.items()}
                for n,a in x.items():assert dict(extended(n,l,-d))[m]==conj(a)
                if m&48==0:assert x==z
                if m&48==48:
                    assert x==dict(original(m,R if l==P else Q,d))

def split_run(job):
    c24.rule=extended
    w,i,d=job
    r=Named(WORDS[w],i)
    h=int(d==-1)
    def push(state,law,t):
        p=step(r,state,None,law,d)[0]
        assert sum(map(norm,p.values()))==DEN**(2*t)
        return p
    def read(state,n):
        return F(sum(norm(v)for z,v in state.items() if flags(z[1])[2]),DEN**(2*n))
    rows={}
    u0={r.init:E}
    for j in range(1,H):
        u0=push(u0,Q,j)
        for law in (P,G):
            u=u0
            for n in range(j+1,H+h+1):
                last=u
                u=push(u,law,n)
                k=n-j-h
                if not k:continue
                value=read(u,n)
                fixed=read(push(last,Q,n),n) if h else value
                rows[w,i,d,j,k,law]=value,fixed
    assert len(rows)==56
    return rows

def split_main(pool,plain):
    verify_extensions()
    jobs=list(product(WORDS,range(24),[1,-1]))
    data={k:v for group in pool.map(split_run,jobs,chunksize=1)for k,v in group.items()}
    P_rows=[]
    for r in plain:
        w,i,d,j,k,e,b,_,e0,_,_,_=r
        x,x0=data[w,i,d,j,k,P]
        z,z0=data[w,i,d,j,k,G]
        P_rows.append([w,i,d,j,k,b,e,x,z,e-x-z+b,x0,z0,e0-x0-z0+b,e0])
    with (OUT/'echo_split.csv').open('w',newline='')as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('word cut sign j k p_q p_echo p_phase p_env delta_interaction p_phase_qread p_env_qread delta_interaction_qread p_echo_qread'.split())
        writer.writerows(P_rows)
    assert len(P_rows)==2688
    stats={}
    for w,d in product(WORDS,[1,-1]):
        key=w+('+' if d==1 else '-')
        a=[r for r in P_rows if r[0]==w and r[2]==d]
        stats[key]={}
        for name,fun in [('phase_given_S',lambda r:r[7]-r[5]),('phase_given_C',lambda r:r[6]-r[8]),('env_given_Q',lambda r:r[8]-r[5]),('interaction',lambda r:r[9]),('phase_given_S_qread',lambda r:r[10]-r[5]),('phase_given_C_qread',lambda r:r[13]-r[11])]:
            v=max(a,key=lambda r:abs(fun(r)))
            stats[key][name]=dict(nonzero=sum(bool(fun(r))for r in a),total=len(a),maximum=str(abs(fun(v))),example=list(map(str,v)))
        print(key,[(name,x['nonzero'],x['maximum'])for name,x in stats[key].items()],flush=True)
    (OUT/'echo_split.json').write_text(json.dumps(stats,indent=2)+'\n')

def main():
    assert __debug__
    OUT.mkdir(exist_ok=True)
    info={}
    with ProcessPoolExecutor(int(os.getenv('ECHO_WORKERS','3'))) as pool:
        for n in [4,24]:
            labels=[''.join(x)for x in product('12',repeat=4)] if n==4 else list(WORDS)
            jobs=list(product(labels,range(1 if n==4 else 24),[1,-1]))
            rows=[r for group in pool.map(solve,jobs,chunksize=1)for r in group]
            assert len(rows)==len(jobs)*28
            with (OUT/f'echo{n}.csv').open('w',newline='') as f:
                writer=csv.writer(f,lineterminator='\n')
                writer.writerow((('motif' if n==4 else 'word cut')+' sign j k p_echo p_q p_vq p_echo_qread p_conjugate delta delta_qread').split())
                for r in rows:writer.writerow((r[0],*r[2:])if n==4 else r)
            for label,d in product(([None] if n==4 else labels),[1,-1]):
                key=(label or 'small')+('+'if d==1 else '-')
                info[key]=summary(rows,label,d)
                print(key,info[key],flush=True)
        split_main(pool,rows)
    (OUT/'echo.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':main()
