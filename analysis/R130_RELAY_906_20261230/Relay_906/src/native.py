"""Closed forms for the actual inter-stream transfers, including transient checks."""
from confirm import *
def test():
    tr=[]
    for sign in (1,-1):
        w='46980';r=induct.find(w,sign)
        E,I=body(r)
        h=r['anchor'];g=r['duration_slope'];p=r['duration0']
        prefix,_,_,_=dense_data(w,sign,h)
        prefix=[row for row in prefix if row[3:] in [(1,3),(3,1)] or row[1:3]==(1,1)]
        def target(n):
            t=n*n+7*n+6 if sign>0 else n*n+6*n+68
            if sign==1:
                a=(0,0) if n%3==2 else(2,2)
                b=(2,2) if n%3==2 else(0,0)
                u=t-1-(n%3==2);c=[3,1,2][n%3]
                return [(t,*a,1,3),(t,*b,3,1),(u,1,1,c,c)]
            return [(t,2,1,1,3),(t,1,0,3,1)]
        j=9 if sign==1 else 5
        assert sorted([row for row in prefix if sign==1 or(row[0]>=68 and row[1:3]!=(1,1))])==sorted([x for n in range(j)for x in target(n)])
        assert h==(138 if sign>0 else 115)
        if sign<0:
            assert sorted([t for t,i,l,a,b in prefix if a!=b and t<68])==sorted([0,2,8,10,37,48]*2)
        stream=[(t,h0,i,l,a,b)for t,h0,i,l,a,b in E if a*b==3 or (sign>0 and (i,l)==(1,1))]
        count=3 if sign>0 else 1
        for k in range(3):
            # Matching three polynomial samples suffices since both have degree at most two in k.
            expected=[e for n in range(j+k*count,j+(k+1)*count) for e in target(n)]
            assert sorted(at(r,stream,k))==sorted(expected)
        for n in range(25):
            for t,i,l,a,b in target(n):tr.append([sign,n,t,str(i)+str(l),str(a)+str(b)])
    write('quadratic','sign n time pair colours',tr)
    print('46980 direct and reverse formulas checked')
if __name__=='__main__':test()
