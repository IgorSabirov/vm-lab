"""Named 24-carrier quantum detector. Run with python3 -B color24.py."""
import os,csv,json,hashlib,itertools
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent
from law import Ring, norm, mul, add, E, O, conj, dot
from color import local, tests_local, LAWS
from arrighi_open_escape import WORDS
H=8
DEN=16
A=21; B=42  # low, high and independent tag bit on each port

@lru_cache(None)
def rule(m,law,d):
    c=m&15; t=m&48
    default='G' if law in ('G','minus','plus') else 'S'
    if not t or law in ('G','S') or not (c&5 and c&10):
        return ((t|local(c,default,d)[0][0],E),)
    if t==48:
        return tuple((t|y,a) for y,a in local(c,law,d))
    # Factorized quantum leg, partner supplied in a deterministic 1->2
    # transition (or 2->1 on reverse) to extract the leg from local().
    mask=5 if t==16 else 10
    partner=15^mask
    c2=(c&mask)|((3 if d==1 else 12)&partner)
    fixed=local(c,default,d)[0][0]&partner
    opts=[]
    for y,(a,b) in local(c2,law,d):
        assert a%2==b%2==0
        opts.append((t|fixed|(y&mask),(a//2,b//2)))
    return tuple(opts)

@lru_cache(None)
def scale(m,law,d):
    return 1 if (not (m&5 and m&10) or law in ('S','G')) else 2**(m>>4).bit_count()

def canonical(z):
    n,b=z
    i=n.index(min(n))
    if i:return (n[i:]+n[:i],b[i:]+b[:i])
    return z

class Named(Ring):
    def __init__(self,word,cut):
        super().__init__(word)
        self.init=(tuple(range(len(word))),bytes(m|(16*m if (i-cut)%24<4 else 0) for i,(_,m) in enumerate(self.start)))
        self.names_q=lru_cache(256)(self.names_q)
    def names_q(self,n):
        return tuple(self.join(self.half(u,1),self.half(v,0))for u,v in zip(n,n[1:]+n[:1]))
    def mov(self,z,d):
        n,b=z
        a,c=(B,A) if d==1 else (A,B)
        return self.names_q(n),bytes((x&a)|(y&c)for x,y in zip(b,b[1:]+b[:1]))
    def rearrange(self,z):
        n,b=z
        if (b[-1]&15,b[0]&15) in ((1,2),(8,4)):
            n=n[-1:]+n[:-1];b=b[-1:]+b[:-1]
        nn=[];bb=bytearray();j=0
        while j<len(b):
            x=b[j];c=x&15;u=n[j];j+=1
            if c in (3,12):
                nn.extend((self.half(u,0),self.half(u,1)))
                bb.extend((x&A,x&B) if c==3 else (x&B,x&A))
            elif j<len(b) and ((c==1 and b[j]&15==2)or(c==8 and b[j]&15==4)):
                nn.append(self.join(u,n[j]));bb.append(x|b[j]);j+=1
            else:nn.append(u);bb.append(x)
        return tuple(nn),bytes(bb)
    def edges24(self,z,law,d):
        n,b=self.mov(self.rearrange(z),1) if d==1 else z
        out=bytearray(len(b));choices=[]
        for i,m in enumerate(b):
            q=rule(m,law,d)
            if len(q)==1:
                out[i]=q[0][0]
                # A single unbranched local transition is exactly +1.
            else:
                choices.append((i,q))
        for option in itertools.product(*(q for i,q in choices)):
            a=(DEN,0)
            for (i,_),(m,w) in zip(choices,option):
                out[i]=m
                r,s=mul(a,w)
                h=scale(b[i],law,d)
                assert r%h==s%h==0
                a=(r//h,s//h)
            t=(n,bytes(out))
            yield canonical(t if d==1 else self.rearrange(self.mov(t,-1))),a

def step(r,psi,hist,law,d):
    res={};t={}
    for z in hist if hist is not None else psi:
        v=psi.get(z,O)
        for y,a in r.edges24(z,law,d):
            if v!=O:res[y]=add(res.get(y,O),mul(v,a))
            if hist is not None:t[y]=t.get(y,0)+norm(a)*hist[z]
    return {y:b for y,b in res.items() if b!=O},t


def local_check():
    tests_local()
    for law in LAWS:
        for t in (0,16,32,48):
            for c in range(16):
                if (t&16 and not c&5)or(t&32 and not c&10):continue
                m=c|t
                for d in (1,-1):
                    q=rule(m,law,d)
                    h=scale(m,law,d)
                    assert len(q)==len(dict(q))
                    assert sum(norm(a) for _,a in q)==h*h
                    if len(q)==1:assert q[0][1]==(h,0)
                    for y,a in q:
                        assert (y&48)==t and bool(y&5)==bool(m&5) and bool(y&10)==bool(m&10)
                        assert scale(y,law,-d)==h
                        assert dict(rule(y,law,-d))[m]==conj(a)
                    if law=='minus':
                        assert {y:norm(a) for y,a in q}=={y:norm(a) for y,a in rule(m,'plus',d)}
                    if law in ('minus','plus','solo') and t==48:
                        assert tuple((y&15,a)for y,a in q)==local(c,law,d)
                # Exact row orthogonality of each tag block.
                for v in range(c):
                    if bool(v&5)!=bool(c&5) or bool(v&10)!=bool(c&10):continue
                    x=dict(rule(m,law,1));y=dict(rule(v|t,law,1))
                    assert dot([conj(a)for a in x.values()],[y.get(k,O) for k in x])==O

def flags(b):
    s=m=hit=0
    for x,y in zip(b,b[1:]+b[:1]):
        a=x&15
        if a in (3,12):
            s+=1
            hit+=bool(x&48)
        elif (a==1 and y&15==2) or (a==8 and y&15==4):
            m+=1
            hit+=bool((x|y)&48)
    return s,m,hit

def geometry_check():
    """All valid tagged two-site masks, including cyclic mergers."""
    r=Named('12',0)
    ms=[m for m in range(64) if (not m&16 or m&5) and (not m&32 or m&10)]
    assert len(ms)==49
    for b in itertools.product(ms,repeat=2):
        z=((0,1),bytes(b))
        y=r.rearrange(z)
        assert canonical(r.rearrange(y))==z
        s,m,t=flags(b)
        assert flags(y[1])==(m,s,t)
        for d in (1,-1):
            u=r.mov(z,d)
            assert canonical(r.mov(u,-d))==z
            for bit in (5,10,16,32):
                ref=sum(bool(o&bit)for o in b)
                assert sum(bool(o&bit)for o in u[1])==sum(bool(o&bit)for o in y[1])==ref

def measure(psi,hist,den,d):
    p=h=n=s=m=z0=0
    for z,v in hist.items():
        b=z[1]
        w=norm(psi.get(z,O))
        a,c,t=flags(b)
        # I is an involution. Active tags are unchanged, local directions
        # exchange. Therefore after the reverse full tick we read post-I
        # and interchange split and merge counts to obtain pre-I values.
        if d==-1:a,c=c,a
        if t:
            p+=w;h+=v;n+=w*t
            if a==c:z0+=w
        s+=w*a;m+=w*c
    return tuple(Fraction(x,den) for x in (p,h,n,s,m,z0))

def execute(job):
    w,i,d,law=job
    r=Named(WORDS[w],i)
    psi={r.init:E};hist={r.init:1}
    rows=[]
    den=1
    for j in range(H+1):
        nxt,h2=step(r,psi,hist,law,d)
        den2=den*DEN
        assert sum(norm(v) for v in nxt.values())==sum(h2.values())==den2**2
        assert set(nxt)<=set(h2)
        old_len=Fraction(sum(len(z[0])*norm(v)for z,v in psi.items()),den**2)
        new_len=Fraction(sum(len(z[0])*norm(v)for z,v in nxt.items()),den2**2)
        obs=measure(psi,hist,den**2,d)if d==1 else measure(nxt,h2,den2**2,d)
        p,h,n,s,m,z0=obs
        assert new_len-old_len==s-m and 0<=z0<=p<=1 and p<=n<=4*p
        if law in ('S','G'):assert p==h and len(nxt)==len(h2)==1
        rows.append((w,i,d,law,j,*obs,old_len,new_len,len(nxt),len(h2)))
        psi,hist,den=nxt,h2,den2
    for n in range(H+1):
        psi,_=step(r,psi,None,law,-d)
        den*=DEN
        assert sum(norm(v)for v in psi.values())==den**2
    assert psi=={r.init:(den,0)}
    return rows

def main():
    assert __debug__
    local_check()
    geometry_check()
    dest=ROOT/'out'
    dest.mkdir(exist_ok=True)
    inputs=dest/'full_ring.csv'
    jobs=list(itertools.product(WORDS,range(24),(1,-1),LAWS))
    with ProcessPoolExecutor(int(os.environ.get('COLOR_WORKERS','3')))as pool:
        rows=[r for group in pool.map(execute,jobs,chunksize=2) for r in group]
    assert len(rows)==len(jobs)*(H+1)
    vals={row[:5]:row[5:]for row in rows}
    with inputs.open()as f:
        tested=0
        for row in csv.DictReader(f):
            if row['law'] not in ('S','G') or int(row['step'])>H+1:continue
            k=(row['word'],int(row['cut']),int(row['sign']),row['law'],int(row['step'])-1)
            p,h,n,s,m,z0,old,new,nx,nh=vals[k]
            assert p==int(row['flag']) and new==int(row['length']) and s==int(row['splits']) and m==int(row['merges'])
            tested+=1
        assert tested==2*24*2*2*(H+1)
    stats={}
    for w in WORDS:
        for d in (1,-1):
            allcases=[(i,j)for i in range(24) for j in range(H+1)]
            def get(law,k,t=0):return vals[w,k[0],d,law,k[1]][t]
            assert all(get('minus',k,1)==get('plus',k,1)for k in allcases)
            def compare(l1,l2,v=0):
                changed=[(i,j) for i,j in allcases if get(l1,(i,j))!=get(l2,(i,j),v)]
                return dict(n=len(changed),first_j=min((j for i,j in changed),default=None),n_j0_7=sum(j<8 for i,j in changed))
            stats[w+str(d)]=dict(minus_vs_plus=compare('minus','plus'),minus_vs_dephased=compare('minus','minus',1),G_vs_S=compare('G','S'),minus_vs_G=compare('minus','G'))
    out=dest/'color24.csv'
    with out.open('w',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('word cut sign law j p p_dephased mean_active_events mean_splits mean_merges p_active_zero_net mean_len mean_len_after n_states_after n_dephased_after'.split())
        w.writerows(rows)
    check=dict(rows=len(rows),roundtrips=len(jobs),ticks_each_direction=H+1,checked_classical=tested,
               max_support=max(r[-2] for r in rows),max_dephased=max(r[-1]for r in rows),statistics=stats,
               control_sha256=hashlib.sha256(inputs.read_bytes()).hexdigest(),output_sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    (dest/'checks24.json').write_text(json.dumps(check,indent=2)+'\n')
    print(json.dumps(check,indent=2))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Use standard interpreter with assertions')
    main()
