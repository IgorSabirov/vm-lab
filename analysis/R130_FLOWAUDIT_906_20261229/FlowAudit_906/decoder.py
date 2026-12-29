"""An extensive set of initial colours hidden from the full forward clocks.
A local inverse reads only reverse E events. Proof of the finite-cone reduction in README.
Use reverse STEP numbers 1..8 (calendar times 0..7).
"""
import sys,csv,math
from itertools import product
from pathlib import Path
from orientation import events,step,parse
out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'data'
tiles=('11','15','51','55')
def word(a):return ''.join('1'+x+'7B' for x in a)
def back(a,n=8):
 z=parse(word(a));log=[];tlog=[]
 for t in range(n):
  x,z=step(z,-1);es=events(x,-1)
  assert not any(m.startswith('merge')for m in es.values())
  for (i,j),m in es.items():
   if i%5==1 and (a[i//5][1]=='5' or t<3):
    assert m=='regular' or t>=7
  log.append({k for k,m in es.items()if m!='hold'});tlog.append(set(es))
 return log,tlog
def decode(e,i,d):
 x=5*i;y=2*i
 bit1=int((x+2,y+1)in e[1])
 bit2=int((x+1,(y+2)%(2*d))in e[7]) if bit1 else int((x+1,y+1)in e[3])
 return ('1' if bit2 else '5')+('5' if bit1 else '1')
def check():
 table=set();ncheck=0
 # 5 tiles suffice both to exclude any first merge, and to cover all inputs in a readout cone.
 for a in product(tiles,repeat=5):
  e,t=back(a)
  for i,tile in enumerate(a):
   assert decode(e,i,5)==tile
   x=5*i;y=2*i
   table.add((tile,int((x+2,y+1)in e[1]),int((x+1,y+1)in e[3]),int((x+1,(y+2)%10)in e[7])))
   ncheck+=1
 assert len(table)==4
 with (out/'decoder.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow(['xy','E_step2_A2B1','E_step4_A1B1','E_step8_A1nextB0']);o.writerows(sorted(table))
 print('contexts',ncheck,'table',sorted(table))
 a=('15','55','11');b=('55','15','11')
 x,y=word(a),word(b)
 assert sorted(x)==sorted(y)and y not in x+x
 e,t=back(a);f,g=back(b)
 assert e[:7]==f[:7] and t==g and e[7]!=f[7]
 print('tight at step 8',x,y,sorted(e[7]^f[7]))
 # Independent enumeration of short rings. Full forward projections compared here at finite times.
 with (out/'family.csv').open('w')as f:
  o=csv.writer(f,lineterminator='\n');o.writerow('d all balanced forward_steps decoded_by_8 E_histories_to_7 balanced_E_histories_to_7'.split())
  for d in range(1,6):
   ref=None;ct=0;q=0;sig=set();balanced=set();hist=[{} for _ in range(8)]
   for a in product(tiles,repeat=d):
    z=parse(word(a));e,_=back(a)
    assert tuple(decode(e,i,d) for i in range(d))==a
    first=tuple(tuple(sorted(v))for v in e[:7]);sig.add(first)
    ct+=1
    for r in range(1,9):
     data=tuple(tuple(sorted(v))for v in e[:r])
     expected=tuple('' if r<2 else tile[1] if r<4 or (tile[1]=='5'and r<8)else tile for tile in a)
     assert hist[r-1].setdefault(expected,data)==data
    if ''.join(a).count('1')==d:q+=1;balanced.add(first)
    log=[]
    for j in range(64):
     y,z=step(z,1)
     positions=tuple((A,B)for m,A,B in y)
     ev=events(y,1)
     assert not any(m.startswith('merge')for m in ev.values())
     log.append((positions,ev))
    if ref is None:ref=log
    assert log==ref
   assert q==math.comb(2*d,d)
   assert [len(set(h.values())) for h in hist]==[r**d for r in (1,2,2,3,3,3,3,4)]
   assert len(balanced)==sum(math.comb(d,i)*sum(math.comb(i,k)for k in range(1+min(i,d-i)))for i in range(d+1))
   o.writerow([d,ct,q,64,ct,len(sig),len(balanced)])
if __name__=='__main__':check()
