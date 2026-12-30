"""Independent inverse G for 130320. Start with colour 1 on all nonempty ports."""
def read(z,b):
    aa=iter(range(3));bb=iter((j+b)%3 for j in range(3))
    return [(('A'+str(next(aa)),1)if v&1 else None,('B'+str(next(bb)),1)if v&2 else None)for v in map(int,z)]
def step(z):
    p=[]
    for a,b in z:
        cy=(0,3,1,2) if a and b else (0,2,1,3)
        p.append(tuple((w[0],cy[w[1]]) if w else None for w in (a,b)))
    q=[(p[k-1][0],p[k][1])for k in range(len(p))]
    acts={};omit=set()
    for k,(a,b) in enumerate(q):
        na,nb=q[(k+1)%len(q)]
        if a and b and a[1]==b[1] and a[1]!=3:
            split=[(a,None),(None,b)]
            acts[k]=split if a[1]==1 else split[::-1]
        if a and not b and not na and nb and a[1]==nb[1]==1:
            acts[k]=[(a,nb)];omit.add((k+1)%len(q))
        if b and not a and not nb and na and b[1]==na[1]==2:
            acts[k]=[(na,b)];omit.add((k+1)%len(q))
    new=[w for k in range(len(q))if k not in omit for w in acts.get(k,[q[k]])]
    y=int(any(a and a[0]=='A2' and a[1]>=2 and b and b[1]%2 for a,b in new))
    # E inspected in physically forward order after reverse I
    E=[(a,b)for a,b in new if a and b and not a[1]==b[1]==2]
    for k,(a,b)in enumerate(new):
        c,d=new[k-1]
        if a and d and not b and not c and d[1]==a[1]==2:E.append((a,d))
    return new,[((len(z)-len(new),y),a[1],b[0])for a,b in E if a[0]=='A0']
def norm(z):
    i=next(k for k,(a,b)in enumerate(z)if a and a[0]=='A0')
    return ' '.join(''.join(w[0]+str(w[1])for w in v if w)or '.'for v in z[i:]+z[:i])
def masked(z):
    i=next(i for i,(a,b) in enumerate(z) if a and a[0]=='A0')
    def raw(v):
        a,b=[x[1]if x else 0 for x in v]
        return format((a&1)+2*(a&2)+2*(b&1)+4*(b&2),'X')
    return ''.join(raw(v)for v in z[i:]+z[:i])
def section(n):
    q=2*n-5
    yield '18422'+'0'*q+'1'
    yield '6098'+'0'*(q+1)+'4'
    yield '37'+'0'*(q+2)+'B'
    yield 'F4'+'0'*(q+1)+'8F'
    for r in range(q+1):
        if r%2:yield '14'+'0'*(q-r)+'822'+'0'*r+'1'
        else:yield '41'+'0'*(q-r)+'288'+'0'*r+'4'
    yield '41288'+'0'*(q+1)+'4'
def run():
    for b in range(3):
        z=read('130320',b)
        for t in range(42):z,_=step(z)
        t=42
        for n in range(3,84):
            f=34+n*n
            assert t==f-1
            for w in section(n):
                assert masked(z)==w,(b,t,n,w,masked(z))
                z,E=step(z)
                if -1<=t-f<=1:
                    p=t-f;v=1+(-p)%3
                    assert E==[((int(p==0),int(p==1)),v,'B'+str((p+2+b)%3))],E
                    assert (v==b+1)==(E[0][2]=='B2')
                else:assert E==[]
                t+=1
        assert t==34+84**2-1
        print('b =',b,', transitions =',t)
if __name__=='__main__':run()
