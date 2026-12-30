import numpy as np
def table(R):
 if R=="12o":return np.array([int(i<32 and ((i&15).bit_count()==1 or (i&15)in (5,10)))for i in range(512)],np.uint16)
 return np.array([int(i<32 and (i&15).bit_count() in R)for i in range(512)],np.uint16)
def mask(x):
 a=x[1:-1,1:-1]*16+x[1:-1,2:]+x[2:,1:-1]*2+x[1:-1,:-2]*4+x[:-2,1:-1]*8
 a+=x[2:,2:]*32+x[2:,:-2]*64+x[:-2,:-2]*128+x[:-2,2:]*256
 return a
def run(R,seed,n,s):
 p=np.zeros((2*n+51,2*n+51),np.uint16);c=p.copy();o=n+25
 for (x,y),v in seed.items():p[y+o,x+o]=v&1;c[y+o,x+o]=v>>1
 if s<0:c,p=p,c
 counts=np.zeros((512,2),np.int64)
 f=table(R);eps=[];trace=[];neigh=[]
 for t in range(n+1):
  b=p+2*c if s>0 else c+2*p
  eps.append(int(np.count_nonzero(b)));trace.append(str(b[o,o]));neigh.append(''.join(map(str,b[o-1:o+2,o-1:o+2].ravel())))
  if t==n:break
  m=mask(c);x=p[1:-1,1:-1]
  counts+=np.bincount((2*m+x).ravel(),minlength=1024).reshape(512,2)
  x^=f[m];c,p=p,c
 return counts,eps,''.join(trace),neigh
def line(k):
 return {(i,0):(1 if i==0 else 2 if i==k-1 else 3) for i in range(k)}
def cross(d):
 x={(i-10,0):v for (i,j),v in line(3).items()}
 return x|{(0,i-10-d):v for (i,j),v in line(3).items()}
