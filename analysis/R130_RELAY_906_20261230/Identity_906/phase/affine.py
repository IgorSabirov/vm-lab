from mixed import *
import mixed
schedules={('7BC',1):(107,252),('7BC',-1):(14,15),('3CF',-1):(784,168),('3ED',-1):(312,713)}
def get(w,s):
    mixed.word=phases.word=w
    anchors[s],sizes[s]=schedules[w,s]
    bank[s]=collect(s);return mixed_collect(s)
def push(m,s):
    return (m//4 if m//4<4 else m//4-7),((m>>1)&1),m&1
def features(w,s):
    pre,block,d,v,cert,start=get(w,s)
    n,x,c=start
    Y=(induct.Aff(n,cert['delta_L']),tuple(induct.Aff(k,h)for k,h in zip(x,cert['delta_x'])),c)
    dt=induct.Aff(anchors[s])
    f={}
    for _ in range(sizes[s]):
        N,X,C=Y
        m=columns(Y,3,s)
        u,Z,_=induct.tick(Y,3,s)
        if m:
            actual_length=N if s==1 else Z[0]
            f[dt.a,dt.b]=(m,actual_length.a,actual_length.b,C)
        dt+=u;Y=Z
    assert [(a,b,m) for (a,b),(m,*_) in f.items()]==[(a+anchors[s],b,m)for a,b,m in block]
    # Direct check of physical event convention and all colours at the base block.
    z=dense.parse(w)
    for j in range(anchors[s]+d):
        y,zz=dense.step(z,s)
        if j>=anchors[s]:
            sl=z if s==1 else zz
            delta=s*(len(zz)-len(z))
            code=4*(delta%7)+2*((dense_events(y,s)>>2)&1)+int(any((m&6)==6 and i==2 for m,i,b in sl))
            expected=[v for (a,b),v in f.items() if a==j]
            if code:
                assert len(expected)==1
                assert (code,len(sl),arr(sl)[2])==(expected[0][0],expected[0][1],expected[0][3])
            else:assert not expected
        z=zz
    return f,d,v
def inside(w,s,f,d,v,a,b,H,h):
    # Physical time is t=s*(j+B)-[s<0]. Require both endpoints inside this same block.
    assert a-anchors[s]>=H-int(s<0) and b>=h
    assert anchors[s]+d-a>=H+int(s<0) and v-b>=h
    hits=[]
    for (u,p),(m,*_)in f.items():
        r=s*(u-a);z=s*(p-b)
        if r<-H:assert z<=-h
        elif r>=H:assert z>=h
        else:
            assert -h<=z<=h
            hits.append((r,z,*push(m,s)))
    return sorted(hits)
def prove():
    cases=[('7BC',1,(205,132),(282,216),10,12),('7BC',1,(414,336),(216,144),9,12),('7BC',1,(504,408),(399,324),14,12),('3ED',-1,(533,232),(651,336),7,8)]
    cache={};out=[];cols=[]
    for w,s in [('7BC',1),('7BC',-1),('3ED',-1)]:
        f,d,v=cache[w,s]=features(w,s)
        for (a,b),(m,n,g,c)in f.items():
            cols.append([w,s,d,v,a,b,*push(m,s),n,g,c])
        if (w,s)==('7BC',-1):
            assert [(a,b)for (a,b),(m,*_) in f.items() if m&1]==[(21,2)]
            assert [(a,b)for (a,b),(m,*_) in f.items() if m&2]==[(21,2)]
    for case,(w,s,x,y,H,h)in enumerate(cases,1):
        f,d,v=cache[w,s]
        ex=[]
        for a,b in [x,y]:
            m,n,g,c=f[a,b]
            hits=inside(w,s,f,d,v,a,b,H,h)
            ex.append(hits)
            out.append([case,w,s,d,v,s*a-int(s<0),s*b,H,h,n,g,c,hits])
        print(case,ex)
        assert [(r,z,d,t)for r,z,d,e,t in ex[0] if d or t]==[(r,z,d,t)for r,z,d,e,t in ex[1] if d or t]
        assert not f[x][0]&2 and f[y][0]&2
        if case==2:assert f[x][3]==f[y][3]==(3,)*6
    rows('windows','case word sign duration slope t0 tslope H0 Hslope N0 Nslope colours entries',out)
    rows('columns','word sign duration slope j0 jslope D E02 Y2 N0 Nslope colours',cols)
if __name__=='__main__':prove()
