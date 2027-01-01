"""Slot model of the unlabelled oriented ring, and finite reversible extension."""
from rings import state,step,Counter,csv,sys,json,Path,necklaces
from itertools import product
def pack(w):
    a=[(i,c) for i,s in enumerate(w) for c in ('','1','0','01')[int(s)]]
    # c=1 is a, c=0 is b; a double has b followed by a.
    return tuple((int(c),a[(j+1)%len(a)][0]-i+(len(w) if j==len(a)-1 else 0)) for j,(i,c) in enumerate(a))
def unpack(x):
    L=sum(d for c,d in x)
    assert L>0
    w=[0]*L
    i=0
    for c,d in x:
        assert d>=0 and not(w[i]&(2-c))
        w[i]|=2-c
        i=(i+d)%L
    assert i==0
    return ''.join(map(str,w))
def scatter(x,D):
    n=len(x)
    a,d=zip(*x)
    f=[int(d[i]==0)-int(d[i]==1 and a[i]==1 and a[(i+1)%n]==0 and d[i-1]>0 and d[(i+1)%n]>0) for i in range(n)]
    return tuple(((a[i]+abs(f[i])+abs(f[i-1]))%2,(d[i]+f[i])%D) for i in range(n))
def reorder(x):
    return tuple(((c+(d==0)+(x[i-1][1]==0))%2,d) for i,(c,d) in enumerate(x))
def shift(x,D,k):
    return tuple((a,(d+k*(a-x[(i+1)%len(x)][0]))%D) for i,(a,d) in enumerate(x))
def forward(x,D):
    return shift(reorder(scatter(x,D)),D,1)
def reverse(y,D):
    return scatter(reorder(shift(y,D,-1)),D)
def add(y,z,D,k):
    return tuple(((a+k*c)%2,(b+k*d)%D) for (a,b),(c,d) in zip(y,z))
def gate(x,y,D):
    y=add(y,forward(x,D),D,1)
    x=add(x,reverse(y,D),D,-1)
    return y,x
def gate_inverse(y,x,D):
    x=add(x,reverse(y,D),D,1)
    y=add(y,forward(x,D),D,-1)
    return x,y
def compare(out):
    with (out/'slots.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow('L orbits labelled_equivalent with_merge with_double both'.split())
        ct=Counter()
        for n in range(1,10):
            sub=Counter()
            for w,r in necklaces(n):
                x=pack(w)
                if not x:continue
                D=2*n+1
                s=step(state(w));L,a,b=s
                target=''.join(str(((a>>i)&1)+2*((b>>i)&1)) for i in range(L))
                y=forward(x,D);z=unpack(y)
                assert len(z)==len(target) and z in target*2,(w,x,y,z,target)
                assert reverse(y,D)==x
                assert forward(x[1:]+x[:1],D)==y[1:]+y[:1]
                clean=((0,0),)*len(x)
                assert gate(x,clean,D)==(y,clean)
                m='12' in w+w[:1];d='3' in w
                sub.update(dict(classes=1,words=r,merge=int(m),split=int(d),both=int(m and d)))
            wr.writerow([n]+[sub[k] for k in ['classes','words','merge','split','both']])
            ct.update(sub)
    print(ct)
    # Full space, including illegal inputs and non-empty auxiliary registers.
    for D,N in ((2,3),(3,3),(4,2)):
        alphabet=list(product(range(2),range(D)))
        vals=list(product(alphabet,repeat=N))
        images=set()
        for x,y in product(vals,repeat=2):
            z=gate(x,y,D)
            assert gate_inverse(*z,D)==(x,y)
            images.add(z)
        assert len(images)==len(vals)**2
        ct[f'permutation_D{D}_N{N}']=len(images)
    # Coherence obstruction for a global phase twist on three fixed qubits.
    # Derive the reduced density matrix on the first qubit from integer amplitudes / sqrt(2).
    for b in (0,1):
        amplitudes={(0,0,b):1,(1,0,b):(-1)**b}
        twice_rho=[[sum(amplitudes.get((i,u,v),0)*amplitudes.get((j,u,v),0)
                        for u,v in product([0,1],repeat=2)) for j in (0,1)] for i in (0,1)]
        assert twice_rho[0][1]==(-1)**b
    return ct
if __name__=='__main__':
    p=Path(sys.argv[1]);(p/'quantum.json').write_text(json.dumps(compare(p),indent=2)+'\n')
