"""Check the free calendar and exact action cancellation on its cyclic 3 by 3 lattice."""
from analyze import *
shape=Counter()
def model(w,P):
    z=dense.parse(w)
    n=len(z)
    x={i:k for k,(m,i,j)in enumerate(z)if i!=None};y={j:k for k,(m,i,j)in enumerate(z)if j!=None}
    ev={};act=[];members=[set(),set()];seq=[];new=[]
    for t in range(P):
        h,v=dense.step(z,1)
        E,T,A=key(h,1)
        assert E==tuple((i,j)for i in range(3)for j in range(3)if (x[i]-y[j]-t)%n==0)
        r,l=dense.step(v,-1)
        assert key(r,-1)[0]==E and tags(z)==tags(l)
        c=state(z)
        for i,j in E:ev[t,i,j]=(c[i],c[3+j])
        for i,j,b in A:
            members[0].add(i);members[1].add(j);act.append((t,i,j,b))
        seq.append((w,t,' '.join('%d%d=%d%d'%(i,j,*ev[t,i,j])for i,j in E),' '.join('%d%d:%s'%(i,j,k)for i,j,k in A),len(z)))
        z=v
    assert len(ev)==P//n*9 and len(members[0])==len(members[1])=={0:0,2:2,4:3,6:3}[len(act)]
    H=Counter();R=Counter();p=Counter();h=Counter()
    for t,i,j,b in act:
        if b=='+':R[t,i,j]=1
        if b=='-':R[(t-1)%P,i,j]=-1
        if b=='C':H[(t+1)%P,i,j]=1
        if b=='M':H[t,i,j]=-1
    assert set(H)<=set(ev) and set(R)<=set(ev)and len(H)+len(R)==len(act)
    for e,(ci,cj)in ev.items():
        t,i,j=e
        k=(i+1)%3;l=(j-1)%3
        a=(x[k]-x[i])%n;b=(y[j]-y[l])%n
        u=(t+b)%P,i,l
        v=(t+a)%P,k,j
        d=(t+a+b)%P,k,l
        assert u in ev and v in ev and d in ev
        assert R[e]+H[d]==0
        if R[e]:
            assert ((ev[e],ev[d])==((1,1),(2,2))if R[e]>0 else (ev[e],ev[d])==((2,2),(3,3)))
            h[R[e]]+=1
        if (ci,cj)==(3,3)or ev[d]==(1,1):
            assert (ev[d]==(1,1))==(nact:=bool(act))
            assert (ci,cj)==(3,3)
            if nact:assert ev[u]==(1,3) and ev[v]==(3,1)
            shape[len(act),int((ci,cj)==(3,3)),H[e],10*ev[u][0]+ev[u][1],10*ev[v][0]+ev[v][1],10*ev[d][0]+ev[d][1]]+=1
        if (ci,cj)==(3,3):
            assert ev[u][0]==ev[v][1]==1
            p[H[e],int(ev[u]==(1,1))+int(ev[v]==(1,1))]+=1
    return seq,len(act),tuple(map(len,members)),h,p
def main(d):
    a=Counter();f=Counter();tr=[];seen=set()
    for r in csv.DictReader(open(d/'ambiguous.csv')):
        P,=set(map(int,r['periods'].split()))
        for w in r['words'].split():
            seq,n,active,h,p=model(w,P)
            a[n,*active,h[1],h[-1]]+=1
            for key,count in p.items():f[n,*key]+=count
            if n not in seen or w in ('96F0','F960','3DE','6F9','E1582','D14A2'):
                tr.extend(seq);seen.add(n)
    for name,cols,rows in [('shape','actions entry_33 H colour_u colour_v colour_d count',[(*k,n)for k,n in sorted(shape.items())]),('links','actions activeA activeB plus_to_minus minus_to_plus starts',[(*k,n)for k,n in sorted(a.items())]),('after33','actions delayed outgoing_11 occurrences',[(*k,n)for k,n in sorted(f.items())]),('traces','word t E_colours actions N',tr)]:
        with (d/(name+'.csv')).open('w')as file:
            out=csv.writer(file,lineterminator='\n');out.writerow(cols.split());out.writerows(rows)
    print(a,f,shape)
if __name__=='__main__':main(Path(sys.argv[1]))
