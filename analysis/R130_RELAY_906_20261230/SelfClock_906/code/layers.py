from clocks import *
base={'U':'491550','V':'495550','W':'494550'}
def word(name):return ''.join(base[a]for a in name)
def hist(x,s=1,n=100):
 z=dense.parse(word(x))
 for t in range(n):
    y,z=dense.step(z,s)
    acts=[];pair=[]
    for h,(m,a,b)in enumerate(y):
       if m==3 or m==12:acts.append(('+',a,b,m))
       m1,u,v=y[(h+1)%len(y)]
       if (m,m1)==(1,2):acts.append(('-',a,v,3))
       if (m,m1)==(8,4):acts.append(('-',u,b,12))
    A,B=tagged(y)
    for i,j,x0,y0 in marks(y,s):
       pair.append((i,j,A[i],B[j]))
    yield t,cut(y),A,B,pair,acts
def compare(a,b,s=1,n=200):
 for x,y in zip(hist(a,s,n),hist(b,s,n)):
    if [u[:2]for u in x[4]]!=[u[:2]for u in y[4]]:return x[0],x,y
 return None,None,None
