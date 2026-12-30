"""Compare contact and geometry calendars reflected in the three recurrent roles."""
from check import *
def history(w,s):
    r=induct.find(w,s);B,H=body(r);z=r["anchor"];pref,act,*_=dense_data(w,s,z)
    T=r['duration0'];V=r['duration_slope']
    def records(ee,ii):
        d=defaultdict(lambda:[0,0,'-'])
        for t,i,j,x,y in ee:d[t,i,j][0:2]=[x,y]
        for t,i,j,m in ii:d[t,i,j][2]=m if s==1 else {'12':'3','3':'12','84':'C','C':'84'}[m]
        return d
    out={}
    for k in [-1,0,1,2]:
        if k<0:d=records(pref,act)
        else:d=records(at(r,B,k),at(r,H,k))
        for (t,i,j),mark in d.items():
            u=s*t+(s-1)//2
            out[u,i,j]=(mark[0],mark[1],mark[2],None if k<0 else s*(T+V*k),k)
    # Full stride via the affine phase of each event.
    for k in range(3):
        base=z+T*k+V*k*(k-1)//2
        for a,b,i,j,*_ in B+H:
            u=s*(base+a-z+b*k)+(s-1)//2
            x,y,m,_,v=out[u,i,j]
            assert v==k
            out[u,i,j]=(x,y,m,s*(T+V*k+b),k)
    return out
def evaluate(w,S):
    hist={**history(w,-1),**history(w,1)}
    groups=defaultdict(list)
    for (t,i,j),v in hist.items():groups[i,j].append((t,*v))
    phi,={(i+j)%3 for i,j in S}
    data={}
    for (i,j),events in groups.items():
        u,v=(phi-j)%3,(phi-i)%3
        ds=[]
        for d in [-2,0,2]:
            for t,x,y,m,f,k in events:
                if k==2:continue
                other=hist.get((t+d,u,v))
                if other is None or other[:3]!=(y,x,m) or (k==1 and (f!=other[3]or other[4]<0)):break
            else:ds.append(d)
        assert len(ds)==1,(w,i,j,ds)
        data[i,j]=ds[0]
        if (i,j)in S:assert ds[0]==0
    assert len(data)==9
    offsets=[data[i,(phi-i-1)%3]for i in range(3)]
    assert sorted(offsets)in ([0,0,0],[-2,0,2])
    h=[0,-offsets[0],-offsets[0]-offsets[1]]
    for (i,j),d in data.items():assert d==h[i]-h[(phi-j)%3]
    return [w,phi,*offsets,*h]
if __name__=='__main__':
    times=defaultdict(set)
    for x in table('front'):times[x['word']].add(tuple(map(int,x['actor'])))
    rows=[evaluate(w,P) for w,P in times.items()]
    print('all events:',Counter(any(v[2:5])for v in rows if v[0]!='7BC'))
    save('symmetry','word phi d0 d1 d2 h0 h1 h2',rows)
