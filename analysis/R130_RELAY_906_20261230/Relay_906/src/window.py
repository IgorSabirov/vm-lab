"""Identity_906 Case 2 — compare full event and carrier colours under rotation of both sets of labels, no geometric distances."""
from confirm import *
def spin(e,r):
    return sorted((t,h,(i+r)%3,(j-r)%3,*v)for t,h,i,j,*v in e)
def main():
    w='7BC';r=induct.find(w,1);E,I=body(r)
    assert (r['anchor'],r['duration0'],r['duration_slope'],r['delta_L'])==(107,642,576,36)
    slots=list(csv.DictReader(open('inputs/windows.csv')))[2:4]
    assert all(a['word']=='7BC'and a['case']=='2'for a in slots)
    ctr=[(int(a['t0']),int(a['tslope']))for a in slots]
    assert ctr==[(414,336),(216,144)]
    def events(c,L):
        t,h=c;out=[]
        assert t-9>=107 and h>=12 and t+9<107+642 and h+12<=576
        for a,b,*v in L:
            x=a-t;y=b-h
            if x< -9:assert y<=-12
            elif x>9:assert y>=12
            else:
                assert abs(y)<=12
                out.append((x,y,*v))
        return out
    EE=[events(c,E)for c in ctr];II=[events(c,I)for c in ctr]
    assert spin(EE[0],1)==sorted(EE[1]) and spin(II[0],1)==sorted(II[1])
    for i,ev in enumerate(EE):
        assert [(t,h)for t,h,q,j,x,y in ev if q==2 and x>=2 and y%2]==[(0,0)]
        assert [t for t,h,q,j,x,y in ev if (q,j)==(0,2)]==([]if i==0 else[0])
        assert all(x==y for t,h,q,j,x,y in ev)
    head=r['state'];f=Aff(head[0],36),tuple(Aff(a,b)for a,b in zip(head[1],r['delta_x'])),head[2]
    t=Aff(107);found=[]
    for _ in range(r['period_blocks']):
        if (t.a,t.b) in ctr:
            assert f[2]==(3,)*6
            assert f[0]==Aff(45 if t.a==414 else 33,36)
            found.append(t.a)
        dt,f,_=tick(f,3,1);t+=dt
    assert found==[216,414]
    write('window','centre family offset slope A B data',[(c,key,t,h,p,q,''.join(map(str,m)))for index,(c,b) in enumerate(ctr)for key,l in [('E',EE),('I',II)]for t,h,p,q,*m in l[index]])
    dense.law='G';z=dense.parse(w)
    tests=[]
    for k in range(7):
        a,b=[642*k+288*k*(k-1)+t+h*k for t,h in ctr]
        H=8+12*k
        for c,rot0 in [(b,0),(a,1)]:
            if k==0 and c==b: j=0
            while j<c-H:z=dense.step(z,1)[1];j+=1
            data=[]
            for u in range(-H,H+1):
                f,z=dense.step(z,1);j+=1
                def masks(row):
                    return sorted((v,-1 if i==None else (i+rot0)%3,-1 if l==None else(l-rot0)%3) for v,i,l in row if v)
                data.append([masks(f),masks(dense.I(f)),masks(dense.Q(dense.I(f),1)),masks(z),len(z)-len(f),sum(i==2 and v&6==6 for v,i,l in f)])
            if c==b:baseline=data
            else:assert baseline==data
        tests.append((k,a,b,H,len(baseline)))
    write('window_check','k t0 t1 H ticks',tests)
    print('window case 2, arbitrary affine k, dense rows',sum(row[-1]for row in tests))
if __name__=='__main__':main()
