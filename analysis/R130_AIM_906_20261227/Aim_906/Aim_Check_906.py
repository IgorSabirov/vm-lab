"""Standalone exact check for the 5x5 event and its prehistory, Python >=3.10. No third party packages."""
from itertools import product
assert __debug__, "use python3 without -O"
R,Q,M=1,12,2
def xy(j,x,y):return (j%5+x)%5+5*((j//5+y)%5)
ax=[[xy(j,*z) for z in ((-1,0),(1,0),(0,1),(0,-1))] for j in range(25)]
diag=[[xy(j,x,y) for x in (-1,1) for y in (-1,1)] for j in range(25)]
def swap(c):return (0,2,1,3)[c]
def J(a):return tuple(map(swap,a))
def setcell(a,i,c):return a[:i]+(c,)+a[i+1:]
def rule(a,j):
    return int(1<=sum(a[k]>>1 for k in ax[j])<=2 and all(a[k]<2 for k in diag[j]))
def step(a,s=1,force=None):
    if s<0:return J(step(J(a),1,force))
    return tuple((a[j]>>1)+2*((a[j]&1)^(force if j==R and force!=None else rule(a,j))) for j in range(25))
def run(a,n,s=1):
    for i in range(n):a=step(a,s)
    return a
def start(u,v):
    return tuple(map(int,'0%d0000000002%d201202000000'%(u,v)))
def word(a):return ''.join(map(str,a))
def check():
    periods=[704,248,114,554]
    src=['0000021011120101000001210','1002100200220201201000010']
    assert len(set(src))==2
    for s in (1,-1):
        orient=lambda a: a if s==1 else J(a)
        for j,(u,v) in enumerate(product([1,2],repeat=2)):
            a=orient(start(u,v))
            assert len(a)==25 and 3 not in a
            if v==2:
                earlier=orient(tuple(map(int,src[u-1])))
                assert not any(earlier[k] for k in [R,Q,M]) and 3 not in earlier
                assert run(earlier,46,s)==a
                assert run(a,46,-s)==earlier
            p=a
            for i in range(1,periods[j]+1):
                b=step(p,s)
                assert step(b,-s)==p and (b==a)==(i==periods[j])
                p=b
            m=run(a,6,s);pre=step(m,s);end=step(pre,s)
            assert (m[M]==3)==(u==v)
            assert (orient(m)[R]>>1)==(u==1)
            assert rule(orient(pre),R)==(u!=v)
            assert orient(end)[R]==2*(v==1)
            assert orient(step(pre,s,0))[R]==2*(u==1)
            assert orient(step(pre,s,1))[R]==2*(u==2)
            for c in range(4):
                p=step(setcell(m,M,c),s)
                assert rule(orient(p),R)==(c!=3)
                assert (step(p,s)[R]==end[R])==((c==3)==(u==v))
            again=word(run(setcell(end,R,c),8,s)[R] for c in range(4))
            assert len(set(again))>1
            if s==1:assert again==['3030','2003','2311','0310'][j]
            print('sign',s,'initial',a[R],a[Q],'M6',m[M],'action',rule(orient(pre),R),'R8',end[R],'second',again,'period',periods[j])
    print('PASS')
if __name__=='__main__':check()
