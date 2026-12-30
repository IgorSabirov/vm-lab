import sys,itertools,hashlib,os,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent/'source'))
import dense,port
assert __debug__
def word(pat,col):
    m=iter(col)
    u=[0,1,4,5]
    return ''.join('%X'%((u[next(m)] if x&5 else 0)+(2*u[next(m)] if x&10 else 0)) for x in map(lambda c:int(c,16),pat))

def order(z):
    return [u for _,a,b in z for u in [a,-1-b if b!=None else None] if u!=None]
def canonical(z):
    i=next(i for i,(_,a,b) in enumerate(z) if b==0)
    return z[i:]+z[:i]
def unpack(z,c):
    u=[0,1,4,5]
    return canonical([((u[c[a]] if a!=None else 0)+(2*u[c[b]] if b!=None else 0),a,-b-1 if b!=None else None) for a,b in z])
def index(z,r):
    ans=0
    for m,a,b in z:
        if a!=None:ans+=r[a]*(((m&1)+(m>>1&2))%3)
        if b!=None:ans+=r[-b-1]*(((m>>1&1)+(m>>2&2))%3)
    return ans
def run(pat,law,s,T,out):
    import array
    dense.law='G' if law=='fix' else law
    t0=time.monotonic()
    ids=order(dense.parse(pat)); powers={k:3**(5-i) for i,k in enumerate(ids)}
    rr=port.rules[dense.law]
    if s<0:rr=tuple(port.inv(x) for x in rr)
    buf=array.array('H')
    for col in itertools.product((1,2,3),repeat=6):
        w=word(pat,col);z0=dense.parse(w);z=z0
        x,c=port.word([int(i,16) for i in w]);assert unpack(x,c)==canonical(z)
        for t in range(T+1):
            k=index(z,powers)
            buf.extend((k,len(z)))
            if t==T:break
            if law=='fix':
                if s>0:z=dense.L(dense.Q(z,s),s)
                else:z=dense.Q(dense.L(z,s),s)
            else:z=dense.step(z,s)[1]
            if t<8:
                if s<0:c=port.colour(x,c,rr);x=port.shift(x,-1)
                if law!='fix':x=port.rewrite(x,c,s)[0]
                if s>0:x=port.shift(x,1);c=port.colour(x,c,rr)
                assert unpack(x,c)==canonical(z)
        if law=='G':
            for t in range(T):z=dense.step(z,-s)[1]
            assert canonical(z)==canonical(z0)
    if sys.byteorder!='little':buf.byteswap()
    with open(out/f'{pat}_{law}_{s}.dat','wb') as f:buf.tofile(f)
    print(pat,law,s,T,ids,round(time.monotonic()-t0,3),flush=True)
if __name__=='__main__':
    out=Path(sys.argv[1]);out.mkdir(exist_ok=True,parents=True)
    # G receives 257 steps to obtain central differences at ±256.
    for law in ('G','fix','S','F'):
        for pat in ('7BC','46980'):
            for s in (+1,-1):
                run(pat,law,s,257 if law=='G' else 256,out)
