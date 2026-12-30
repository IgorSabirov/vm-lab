from single import *
def rename(z,A,B):
 return [(m,None if a==None else (a+A)%3,None if b==None else (b+B)%3) for m,a,b in z]
def mirrored(w):
 return canon(''.join('%X'%((m&5)*2+(m&10)//2)for m in (int(c,16)for c in w[::-1])))
def record(z):
 w=word(z);t,e,y=read(z)
 return (*obs(z,d.step(z,1)[1]),int(bool(e&4)),int('7'in w),int('B'in w),t,e,canon(geom(z)),''.join(sorted(w)),sum((1+z[i-1][0])*(1+m)*(1+z[(i+1)%len(z)][0])for i,(m,a,b)in enumerate(z))%7)
def named(z):
 k=next(i for i,(_,a,b)in enumerate(z)if b==0);v=z[:];v[k],v[k-1]=v[k-1],v[k];return v
def full(z,period):
 out=[]
 for i in range(period):
  out.append(record(z));w=d.step(z,1)[1];assert anchor(d.step(w,-1)[1])==anchor(z);z=w
 return out,z
def checkG(z,op):
 z2=op(z)
 for i,A,B in itertools.product(range(len(z)),range(3),range(3)):
  a=op(rename(rot(z,i),A,B))
  assert a==rename(rot(z2,i),A,B)
  for s in (1,-1):
   x,y=a,z2
   for j in range(16):
    x,y=take((x,y),s)
    assert anchor(x)==anchor(rename(y,A,B))
def main():
 recs=[];aRows=[];namedRows=[];end=[]
 p=('121020012','121200102')
 assert mirrored(p[0])==canon(p[1])!=canon(p[0])
 for b in range(3):
  data=[]
  for w in p:
   z=parse(w,b);obs0,t=full(z,10)
   assert anchor(t)==z
   data.append(obs0)
   assert all(a[4]==a[5]==0 for a in obs0)
   for j,row in enumerate(obs0):recs.append([w,b,j,*row])
   a=named(z);namedRows.append([w,b,word(a),canon(geom(a)),*[len(d.step(a,s)[1])for s in (1,-1)]])
  assert ([r[:3]for r in data[0]]==[r[:3]for r in data[1]])==(b!=1)
  assert [r[9]for r in data[0]]==[r[9]for r in data[1]]
  assert [r[0][-1]for r in data]==[5,3]
 assert namedRows[0][3]!=namedRows[2][3]
 for w in ('41BA209','6015728'):
  z=d.parse(w);assert sum(a!=None for m,a,b in z)==sum(b!=None for m,a,b in z)==4
  e=any((a,b)==(0,2) and m!=12 or m==8 and b==2 and z[(i+1)%len(z)][:2]==(4,0) for i,(m,a,b) in enumerate(z))
  print(w,geom(z),'E02',int(e),'q31',int('7' in w));assert not e
 for name,U,op,pr in [
  ('candidate',list(map(d.parse,p)),lambda z:inj(z)[0],(1,-1)),
  ('reflected',list(map(d.parse,p)),lambda z:inj(z,'012')[0],(1,-1)),
  ('isolated',[parse(w,2)for w in ('600740200','700640200')],lambda z:shift(z,1)[0],(3,-4)),
  ('other_cycle',[parse(w,2)for w in ('600740200','700640200')],lambda z:shift(z,-1)[0],(4,-3)),
  ('silent',[rename(d.parse(w),1,0) for w in ('0018810A1','0018A1081')],lambda z:hit(z,'12',1)[0],(0,0)),
  ('audible',[rename(d.parse(w),1,0) for w in ('0018810A1','0018A1081')],lambda z:hit(z,'12',-1)[0],(9,-6))]:
  R=[op(z) for z in U]
  for z in U:checkG(z,op)
  if name in ('candidate','reflected'):assert all(len(inj(z,'120'if name=='candidate'else'012')[1])==1 for z in U)
  if name in ('isolated','other_cycle'):
   assert all(shift(z,1)[1]==[6]for z in U)
   assert [canon(word(z))for z in R]==[canon(q)for q in (('007408006','006408007')if name=='isolated'else ('00740A006','00640A007'))]
  for Z in ([U,R] if name=='silent' else [U] if name not in ('candidate','reflected')else []):
   (A,x),(B,y)=[full(z,9)for z in Z]
   assert anchor(x)==anchor(Z[0])and anchor(y)==anchor(Z[1])
   assert canon(word(x))!=canon(word(y))
   assert all(a[:-1]==b[:-1]for a,b in zip(A,B))
   assert all(len(a)==len(b) for a,b in zip(A,B))
  for s,f in zip((1,-1),pr):
   x,y=R;first=0
   for n in range(65):
    aRows.append([name,s,n,word(x),word(y),len(x),len(y),canon(geom(x)),canon(geom(y))])
    if not first and len(x)!=len(y):first=s*n
    if n==abs(f):end.append([name,s,word(R[0]),word(R[1]),f,len(x),len(y)])
    x,y=take((x,y),s)
   assert first==f
 print('controls',len(end))
 write('candidate','word b t D Y2 XOR E02 q31 q13 T_bits E_bits Gamma histogram Z7',recs)
 write('named','word b hit Gamma Lplus Lminus',namedRows)
 write('echo','trial sign j X Y Lx Ly GammaX GammaY',aRows)
 write('first','trial sign hitX hitY t Lx Ly',end)
if __name__=='__main__':main()
