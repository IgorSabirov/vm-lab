from recover import *
def generate(w,a,b,T,R):
    z=labels(w,a,b)
    for i in range(R-T):_,z=dense.step(z,-1)
    log=[];ll=[];target=None
    for i in range(2*R):
        if i==R:target=canonical(z)
        ll.append(len(z))
        y,u=dense.step(z,1)
        log.append((len(u)-len(z),int(any(m&6==6 and a==2 for m,a,b in z)),int(any(a==0 and k==2 for a,k,*_ in marks(y,1)))))
        z=u
    ll.append(len(z))
    phase=R-min((i for i,L in enumerate(ll)if L<=6),key=lambda i:(abs(i-R),i))
    return log,phase,target
def check(z,r):
    assert len(z)==r['N']
    for k in range(6):
        t=z[r['positions'][k]]
        assert t[1+k//3]==k%3 and verify.decode(t[0])[k//3]==r['colours'][k]
if __name__=='__main__':
    names=['7BC','3ED','4E0092','420492','710A48','502B48']
    tests=[]
    for j,w in enumerate(names):
        for s in (1,-1):
            R=1300;T=s*1024
            a,b=j%3,(1+j//2)%3
            data,phase,z=generate(w,a,b,T,R)
            u=solve(sys.argv[1],data)
            assert u['phase']==phase
            check(z,u)
            tests.append([w,a,b,T,R,u['phase'],u['N'],*u['positions'],*u['colours'],u['anchor'],u['word_at_anchor'],u['offset_at_anchor']])
            if j==0:Path('out/window'+str(s)+'.txt').write_text(''.join('%d %d %d\n'%t for t in data))
    emit('blind','source a b t radius phase N A0 A1 A2 B0 B1 B2 cA0 cA1 cA2 cB0 cB1 cB2 anchor word offset',tests)
