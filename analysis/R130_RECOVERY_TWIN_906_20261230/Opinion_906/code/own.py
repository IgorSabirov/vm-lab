"""Compare EACH perturbed state to its own undisturbed copy."""
from pair import *
def table(n,cols,rows):
 with open('comparison/'+n+'.csv','w',newline='')as f:
  c=csv.writer(f,lineterminator='\n');c.writerow(cols.split());c.writerows(rows)
def main():
 rows=[];test=[];zero=[]
 for r,h in zip(csv.DictReader(open('results/by_input.csv')),csv.DictReader(open('results/anon.csv')),strict=True):
  assert r['X']==h['X']and r['Y']==h['Y']and r['sign']==h['wait_sign']
  if r['type']!='one_periodic':continue
  s=int(r['sign']);i='X' if r['kappaX']=='0'else 'Y'
  z=d.parse(r[i])
  for _ in range(int(h['delay'])):z=d.step(z,s)[1]
  t=shift(z,1)[0]
  assert canon(word(t))==r['hit'+i]
  assert canon(word(t))!=canon(word(z))
  for d0 in (1,-1):
   a,b=z,t
   for j in range(9):
    assert canon(geom(a))==canon(geom(b))
    assert read(a)[:2]==read(b)[:2]
    rows.append([r['X'],r['Y'],s,i,d0,j,word(a),word(b),canon(geom(a)),*read(a)[:2]])
    a,b=take((a,b),d0)
   assert anchor(a)==anchor(z) and anchor(b)==anchor(t)
 assert len(rows)==216
 for b in range(3):
  Z=[parse(w,b)for w in ('B00E00205','E00B00205')]
  for z in Z:
   assert shift(z,1)[1]==[6];checkG(z,lambda t:shift(t,1)[0])
  assert mirrored(word(Z[0]))!=canon(word(Z[1]))
  for s in (1,-1):
   x,y=Z;a,c=[shift(z,1)[0]for z in Z]
   first=0
   for j in range(9):
    X,Y=record(x),record(y)
    assert X[:-1]==Y[:-1] and geom(x)==geom(y)
    assert canon(geom(y))==canon(geom(c)) and read(y)[:2]==read(c)[:2]
    if not first and canon(geom(a))!=canon(geom(x)):first=j*s
    if not b:
     test.append([s,j,word(x),word(y),word(a),word(c),geom(x),canon(geom(a)),canon(geom(c)),len(a),len(c),*X[:8],X[-1],Y[-1]])
     if s==1 and j==6 or s==-1 and j==2:
      zero.append([s,j,word(d.step(a,s)[0]),word(d.step(c,s)[0])])
    x,y,a,c=take((x,y,a,c),s)
   assert [anchor(x),anchor(y)]==Z and anchor(c)==shift(Z[1],1)[0]
   assert first==(7 if s>0 else -3)
 table('preserved','X Y schedule preserved ray j pristine perturbed Gamma T E',rows)
 table('witness','ray j X Y hitX hitY Gamma_raw Gamma_hitX Gamma_hitY L_hitX L_hitY D Y2 XOR E02 q31 q13 T_bits E_bits Z7X Z7Y',test)
 table('transition','sign j preI_hitX preI_hitY',zero)
 print('Periodic cases and witness checked.')
if __name__=='__main__':main()
