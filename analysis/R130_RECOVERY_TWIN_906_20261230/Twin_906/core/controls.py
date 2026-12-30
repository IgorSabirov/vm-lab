"""All 64 inputs and every subset of the six possible locations. Only the column 'natural'
uses the actual choice of sites of the anonymous pulse at t=0."""
from shift import *
def masked(z,m):
 y=z[:]
 for i,b in enumerate(m):
  if b=='0':continue
  k=12*i+8
  def read(j):return z[(k+j)%len(z)]
  assert [read(j)[0]for j in (0,1,3,4)]==[2,4,0,4]
  changes=[(12,read(1)[1],read(0)[2]),read(2),(0,None,None),(1,read(4)[1],None),(0,None,None)]
  for j,p in enumerate(changes):y[(k+j)%len(z)]=p
 return y
def run():
 counts=Counter();rows=[]
 for i in range(64):
  w=format(i,'06b')
  z=init(w);actual,hits=delta(z)
  assert delta(actual)[0]==z
  chosen=''.join(str(int(12*k+8 in hits))for k in range(6))
  assert actual==masked(z,chosen)
  base=[z]
  for t in range(8):base.append(move(base[-1],1))
  for j in range(64):
   which=format(j,'06b');r=which.count('1')
   f=sum(c==m=='1'for c,m in zip(w,which))
   u=masked(z,which)
   eq=[];sizes=[]
   for t in range(9):
    eq.append(int(lab(u)==lab(base[t])))
    sizes.append(len(u))
    if t==2:
     for l,(b,c) in enumerate(zip(w,which)):
      mask,=[m for m,a,jj in u if a==5+6*l and jj==1+2*l]
      assert mask==int((('B','F') if c=='0' else ('3','7'))[int(b)],16)
    if t==5 and r and not f:
     assert eq[-1]
     assert local.observe(u)[:2]==local.observe(base[t])[:2]
    if t<8:u=move(u,1)
   assert len(u)==48-f
   if not f:
    assert all(eq[5:])and ensemble.family(word(u))
    if r:assert not any(eq[:5])
   if j and not f:assert sizes[:6]==[72,72+r,72+r,72+2*r,72+r,66]
   assert sizes[3]==72+2*r-f
   if which==chosen:counts[r,f]+=1
   rows.append([w,which,int(which==chosen),r,f,*sizes,''.join(map(str,eq))])
 table('controls','layout subset natural strikes failures '+' '.join('L'+str(i)for i in range(9))+' position_agreement',rows)
 table('control_counts','strikes failures inputs',[[*k,v]for k,v in sorted(counts.items())])
 print('Natural guard',counts)
 print('All subsets',len(rows),'recovery predictions',sum(r[4]==0 and r[3]>0 for r in rows))
if __name__=='__main__':run()
