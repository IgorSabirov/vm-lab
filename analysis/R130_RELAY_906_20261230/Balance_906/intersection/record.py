import dense
def get(z,s,t):
 d={};x={};u={}
 for i,(m,a,b)in enumerate(z):
  if a!=None:x[a]=int(bool(m&4))
  if b!=None:u[b]=int(bool(m&8))
  if a!=None and b!=None and m!=(12 if s==1 else 3):d[a,b]=t
  v,j,k=z[(i+1)%len(z)]
  if s==1 and (m,v)==(8,4):d[j,b]=t
  if s==-1 and (m,v)==(1,2):d[a,k]=t
 return d,x,u
