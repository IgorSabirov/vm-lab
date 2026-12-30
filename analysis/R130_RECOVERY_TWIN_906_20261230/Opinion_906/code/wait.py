"""Trigger at an isolated single port. Both directions of the waiting stage and the read-out are tested separately."""
from isolated import *
def shift(z,k):
 if k==0:return impulse(z)
 out=z[:];marks=[]
 for i,(m,a,b) in enumerate(z):
  if z[i-1][0]==z[(i+1)%len(z)][0]==0 and m in (1,2,4,8,5,10):
   cycle=(1,4,5) if m&5 else (2,8,10)
   out[i]=(cycle[(cycle.index(m)+k)%3],a,b);marks.append(i)
 return out,marks
def take(t,s):
 return tuple(d.step(z,s)[1]for z in t)
def probe(T,k):
 (x,a),(y,b)=[shift(z,k)for z in T]
 assert len(a)==len(b)<=1
 if not a:return None
 assert shift(x,-k)[0]==T[0] and shift(y,-k)[0]==T[1]
 U=rot(word(T[0]),a[0]-1)[:3]
 assert U==rot(word(T[1]),b[0]-1)[:3]
 assert sorted(word(x))==sorted(word(y))
 R=[U]
 for s in (1,-1):
  w=x,y
  for h in range(1,65):
   w=take(w,s)
   if len(w[0])!=len(w[1]):break
  assert len(w[0])!=len(w[1])
  R.append(h)
 return R
def main():
 data=list(csv.DictReader(open('results/strict.csv')))
 assert len(data)==216
 rows=[];summary=[];pairs=set();orbits=set();eligible=Counter()
 for r in data:
  T=tuple(parse(r[t],int(r['b'+t])) for t in 'XY')
  assert r['pX']==r['pY']=='9'
  xy=lambda U:','.join(sorted(canon(word(z)) for z in U))
  pairs.add(xy(T))
  for sign in (1,-1):
   Z=T;P=[];V={k:[]for k in (1,-1,0)}
   for i in range(9):
    P.append(xy(Z))
    for k in V:
     H=probe(Z,k)
     if H:
      if sign==1 and not i:eligible[k]+=1
      V[k].append((i,*H))
    Z=take(Z,sign)
   assert tuple(map(anchor,Z))==T
   orbits.add(min(P))
   for k,val in V.items():
    assert len(val)==(6 if k else 4)
    i,tr,lp,lm=val[0]
    rows.append([r['group_id'],r['X'],r['bX'],r['Y'],r['bY'],xy(T),min(P),k,sign,i,tr,lp,lm,i+(lp if sign==1 else lm)])
 assert len(pairs)==72
 print('physical pairs',len(pairs),'phase families',len(orbits))
 write('wait','group_id X bX Y bY physical_pair family cycle wait_sign delay triple first_plus first_minus total_same_sign',rows)
 for k in (1,-1,0):
  for sign in (1,-1):
   v=[r for r in rows if r[7:9]==[k,sign]]
   m=[max(r[i]for r in v)for i in (9,11,12,13)]
   assert len(v)==216
   summary.append((k,sign,len(v),eligible[k],*m))
 print(summary)
 write('strategy','cycle wait_sign split eligible_now max_wait max_plus max_minus max_total_same_sign',summary)
if __name__=='__main__':main()
