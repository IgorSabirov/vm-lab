"""Bidirectional intrinsic roles of unchanged G. Six labels are passive verification aids."""
from confirm import *
assert __debug__
def put(path,heads,rows):
    with open(path+'.csv','w')as fh:
        w=csv.writer(fh,lineterminator='\n');w.writerow(heads.split());w.writerows(rows)
def read(H):
    q=list(csv.DictReader(open(f'cand{H}.csv')))
    result={x['word']:x for x in q if int(x['conjugate_L']) or int(x['conjugate_C'])}
    v=list(csv.DictReader(open(f'stats{H}.csv')))
    sums=[sum(int(y[k])for y in v)for k in v[0]if k!='N']
    assert sums[0]==199017 and sums[-1]==0
    assert sums[1]==sums[3]==sums[4]==1227
    assert sums[5]==len(q)and sums[6]==len(result)==2355
    print(H,sums)
    return result
def periodic(w):
    z=dense.parse(w);start=canon(z)
    for t in range(1,161):
        z=dense.step(z,1)[1]
        if canon(z)==start:return t
    return 0
def scan():
    a,b=read(192),read(320);assert a.keys()==b.keys()
    per=[];growing=[]
    for w,r in a.items():
        assert all(r[k]==b[w][k]for k in ('same','exact','conjugate_L','conjugate_C','exact_L','exact_C'))
        p=periodic(w)
        if p:
            per.append([w,p,int(bool(int(r['exact'])))])
        else:
            assert int(r['exact'])==0
            assert r['same']=='4352' and r['conjugate_C']=='0'
            pair=divmod(int(r['conjugate_L']).bit_length()-1,3)
            growing.append((w,pair))
    assert (len(per),sum(t[2]for t in per),len(growing))==(2319,1227,36)
    put('periodic','word period exact',per)
    return growing
def dsign(s,m):return s*(1 if m in ('3','C')else -1)
def run():
    growing=scan();print('growing candidates',len(growing));blocks=[];events=[];rdata=[]
    for w,pair in growing:
        for s in (1,-1):
            r=induct.find(w,s,800)
            E,I=body(r)
            H=r['anchor'];T=r['duration0'];V=r['duration_slope'];g=r['delta_L'];h=r['passages_per_pair']
            assert (h,g,V,r['kappa'])==((3,6,18,'2')if s==1 else(1,2,2,'2'))
            assert h*2==g
            for m in (['84','12']if s>0 else['3']):
                assert [(i,j)for a,b,i,j,u in I if m==u]==[pair]
            # An affine block may start inside a pattern. Check all adjacent
            # actions including the seam for every k using their affine gaps.
            J=I+[(a+b+T,b+V,i,j,p)for a,b,i,j,p in I]
            twins=[]
            for l in range(len(I)):
                a,b,i,j,m=J[l];y,d,u,v,n=J[l+1]
                assert d>=b and y>a
                if y==a+1:
                    assert d==b
                    twins.append((a,b,i,j,m,n))
                    assert (i,j)==(u,v)==pair
                    assert dsign(s,m)==dsign(s,n)==-1
                    assert (m,n)==(('84','12')if s>0 else('3','C'))
            assert len(twins)==1
            a,b,i,j,_,_=twins[0]
            assert (a+(s<0),b,i,j,2,2) in E+[(c+d+T,d+V,u,v,x,y)for c,d,u,v,x,y in E]
            hits=[(c,d,x,y)for c,d,u,v,x,y in E if (u,v)==pair]
            assert len(hits)==h and sum(x==y==2 for c,d,x,y in hits)==1
            if s>0:assert {x for c,d,x,y in hits if x==y}=={1,2,3}
            Q=H+T*2+V
            ep,ip,_,_=dense_data(w,s,Q)
            checkclock(w,s,Q,ep)
            assert [e for e in ep if e[0]>=H]==at(r,E,0)+at(r,E,1)
            assert [i for i in ip if i[0]>=H]==at(r,I,0)+at(r,I,1)
            last=None
            if s>0:
                z=dense.parse(w)
                for t in range(Q):
                    if len(z)<=6:last=(t,rot(cut(z)))
                    z=dense.step(z,s)[1]
                assert last and last[0]<H+T and last[1]=='08C40F'
                rdata.append([w,*pair,*last])
            blocks.append([w,s,*pair,H,T,V,g,h,r['kappa'],a+(s<0),b])
            for c,d,u,v,m in I:events.append([w,s,c,d,u,v,'I',m])
            for c,d,x,y in hits:events.append([w,s,c,d,*pair,'E',str(x)+str(y)])
            if w!='46980':continue
            def mark(k):return 9*k*k+33*k+22 if s>0 else k*k+10*k+78
            p=next(k for k in range(20) if mark(k)==a+(s<0))
            assert mark(p+1)-mark(p)==b+T and V==(18 if s>0 else 2)
            assert [(t,x,y)for t,u,v,x,y in ep if (u,v)==pair and t>=mark(0) and x==y==2]==[(mark(k),2,2)for k in range(20)if mark(k)<Q]
            D=Counter()
            for t,u,v,m in ip:D[t]+=dsign(s,m)
            assert [t for t in range(H,Q-1)if D[t]==D[t+s]==-1]==[mark(k)for k in range(20)if H<=mark(k)<Q-1]
            if s<0:
                assert [(t,D[t])for t in (88,89,90,101,102)]==[(88,0),(89,-1),(90,-1),(101,-2),(102,-1)]
                assert [(t,u,v,m)for t,u,v,m in ip if 88<=t<=90]==[(88,0,2,'12'),(88,1,1,'3'),(89,1,1,'C'),(90,2,0,'C')]
            if s>0:
                ts=[t for t,u,v,x,y in ep if (u,v)==pair]
                F=lambda m:m*m+7*m+5-int(m%3==2)
                assert ts==[F(m)for m in range(len(ts))]
                assert hits==[(149,2,3,3),(175,8,1,1),(202,14,2,2)]
                for i,(c,d,x,y) in enumerate(hits):
                    assert F(9+i)==c and F(12+i)-F(9+i)==d+T
            else:assert [(t,x,y)for t,u,v,x,y in ep if (u,v)==pair and t>=78]==[(mark(k),2,2)for k in range(20)if mark(k)<Q]
    put('blocks','word direction A B anchor T V g h kappa pulse_initial pulse_slope',blocks)
    put('stages','word direction j0 slope A B record content',events)
    put('cuts','word A B last_forward_visit min_rotation',rdata)
    print(len(rdata),'marked starts;',len(blocks),'growing signed affine blocks;',len(events),'roles and actions')
if __name__=='__main__':run()
