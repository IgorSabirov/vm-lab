"""Exact paired test. Clock taps never change the rule. Run in the package root."""
import itertools, sys, math, json, csv
from collections import Counter
from pathlib import Path
sys.path.insert(0,'geometry')
import proof,dense
sys.path.insert(0,'inputs/ring/source')
import port
assert __debug__
out=Path(sys.argv[1])
base=['01020B15130B1544201911','01020B15430B1514201911']
# Source positions read on new sites 9,10,...,16. Selected after search.
pi=(14,16,10,11,12,13,15,9)
def hit(w,r=pi):return w[:9]+''.join(w[i] for i in r)+w[17:]
def shape(w):return proof.proj(dense.parse(w))
def rot(w,i):return w[i:]+w[:i]
def canon(w):return min(rot(w,j) for j in range(len(w)))
def label(z):
 k=next(i for i,(_,_,b)in enumerate(z) if b==0)
 return tuple((a,b)for m,a,b in rot(z,k))
def phases(w,n=6):
 z=dense.parse(w)
 for _ in range(n):z=dense.step(z,1)[1]
 return proof.enc(z)
def table(name,hd,values):
 with (out/name).open('w',newline='') as f:
  r=csv.writer(f,lineterminator='\n');r.writerow(hd.split());r.writerows(values)
def classify():
 dense.law='G'
 family=set()
 # Pull back all 6^3 words; membership is a theorem, not a driving term.
 for pieces in itertools.product(proof.words(0),repeat=3):
  z=dense.parse(''.join(pieces))
  for _ in range(6):z=dense.step(z,-1)[1]
  u=proof.enc(z)
  if sorted(u)==sorted(base[0]):
   for i in range(len(u)):family.add(rot(u,i))
 assert sorted(w for w in family if shape(w)==shape(base[0]))==base
 table('preimages.csv','word geometry t6',[(w,shape(w),phases(w)) for w in sorted(family)])
 stat=Counter();special=[];valid=[]
 for r in itertools.permutations(range(9,17)):
  w,v=[hit(w,r) for w in base]
  assert shape(w)==shape(v)
  damage=not proof.match(shape(w),shape(base[0]))
  flags=(int(damage),int(w in family),int(v in family))
  stat[flags]+=1
  if damage and any(flags[1:]):
   special.append([' '.join(map(str,r)),w,v,*flags])
   if flags[1] and not flags[2]:valid.append(r)
 assert valid[0]==pi and sum(stat.values())==40320
 table('permutations.csv','damaged in_family_A in_family_B count',[(*k,n)for k,n in sorted(stat.items())])
 table('successful.csv','source_indices A_hit B_hit damaged recovered_A recovered_B',special)
 # Shorter cyclic windows, all possible rearrangements via complement matching
 rows=[]
 for h in range(2,10):
  for j,k in enumerate('AB'):
   w=base[j];counts=[]
   for i in range(len(w)):
    counts.append(sum(rot(w,i)[h:]==rot(x,i)[h:] and not proof.match(shape(x),shape(w))for x in family))
   rows.append([h,k,sum(counts),*counts])
   if h<8:assert not any(counts)
 table('windows.csv','size source locations_and_words '+' '.join('start'+str(i)for i in range(22)),rows)
 print('permutations',sorted(stat.items()),'selected',valid[0])
def showevents(z,s):
 T=[];E=[];acts=[]
 for k,(m,a,b) in enumerate(z):
  w,c,d=z[(k+1)%len(z)]
  if a!=None and b!=None:
   T.append((a,b))
   if m!=(12 if s==1 else 3):E.append((a,b))
  if m in (3,12):acts.append((m,a,b))
  if (m,w)==(1,2):
   acts.append((-3,a,d))
   if s<0:E.append((a,d))
  if (m,w)==(8,4):
   acts.append((-12,c,b))
   if s>0:E.append((c,b))
 return tuple(tuple(sorted(x)) for x in (T,E,acts))
def maskhist(w,n=1):
 return sorted(Counter((w+w)[i:i+n]for i in range(len(w))).values())
def ensemble():
 dense.law='G'
 a,b=base
 words=[a*3,a+a+b,b+b+a,b*3]
 rows=[]
 for i,w in enumerate(words):
  for damaged,x in enumerate((w,hit(w))):
   assert Counter(x)==Counter(a*3)
   y=phases(x)
   ok=proof.member(y) and len(y)==45
   assert ok==bool(i<2 or not damaged)
   rows.append(['AB'[i//2],i%2,damaged,x,y,int(ok)])
 for damaged in (0,1):
  assert len(set(canon(r[3])for r in rows if r[2]==damaged))==4
 # Check the finite prefixes of successful and healthy words
 z=[dense.parse(row[3])for row in rows]
 for t in range(7):
  for i in [0,2,4,6]+([1,3] if t else []):
   assert label(z[i])==label(z[0]) and showevents(z[i],1)[:2]==showevents(z[0],1)[:2]
  z=[dense.step(x,1)[1]for x in z]
 table('mixtures.csv','ensemble member kick start t6 correct_family',rows)
def run():
 dense.law='G'
 W=[w for z in base for w in (z,hit(z))]
 assert len(set(map(canon,W)))==4 and all(Counter(w)==Counter(W[0]) for w in W)
 assert all(proof.match(shape(W[i]),shape(W[j]))==(i%2==j%2)for i in range(4)for j in range(4))
 assert all(maskhist(base[0],n)==maskhist(base[1],n) for n in range(1,23))
 assert [proof.member(phases(w)) for w in W]==[True,True,True,False]
 h=maskhist(W[0])
 p,q=[sum(bool(int(m,16)&r) for m in W[0]) for r in (5,10)]
 assert (p,q)==(15,6)
 stats={'inputs':W,'carriers':[p,q],'mask_histogram':dict(Counter(W[0])),'entropy_bits':math.log2(22)-sum(i*math.log2(i)for i in h)/22,'capacity_bits':math.log2(math.comb(44,p+q)),'cases':[]}
 hrows=[];shots=[];tests=[]
 for law,s in itertools.product(('G','S'),(1,-1)):
  dense.law=law
  xs=list(map(dense.parse,W))
  M=4096 if law=='G' else 512
  second=[port.word([int(m,16)for m in w]) for w in W]
  r=port.rules[law]
  if s<0:r=tuple(map(port.inv,r))
  tally=[0]*8;first=[None]*8;latest=[None]*8
  for t in range(M+1):
   proj=[proof.proj(z) for z in xs];L=list(map(len,xs))
   steps=[dense.step(z,s)for z in xs];clocks=[showevents(y,s) for y,_ in steps]
   if t<=12:
    for name,x,rr in zip(['A','Ax','B','Bx'],xs,clocks):
     shots.append((law,s,t,name,proof.enc(x),proof.proj(x),*rr))
   if t<64:
    for i,(z,c) in enumerate(second):
     if s<0:c=port.colour(z,c,r);z=port.shift(z,-1)
     z,ep,cnt=port.rewrite(z,c,s)
     assert sorted((a,-b-1)for a,b in ep)==list(clocks[i][1])
     assert sum(cnt)==len(clocks[i][2])
     if s>0:z=port.shift(z,1);c=port.colour(z,c,r)
     second[i]=z,c
     bits=[0,1,4,5]
     zz=[(bits[c.get(a,0)]+2*bits[c.get(b,0)],a,-b-1 if b!=None else None)for a,b in z]
     assert label(zz)==label(steps[i][1]) and proof.match(proof.enc(zz),proof.enc(steps[i][1]))
   flags=[]
   for i in (0,2):
    flags.extend([proof.match(proj[i],proj[i+1]),label(xs[i])==label(xs[i+1]),clocks[i][:2]==clocks[i+1][:2],clocks[i][2]==clocks[i+1][2]])
   if law=='G' and s==1:
    assert label(xs[0])==label(xs[2]) and clocks[0][:2]==clocks[2][:2]
    if t:assert all(flags[:4]),(t,flags)
    if t>=6:
     n=(math.isqrt(25+4*(t-6))-5)//2
     if t-6==n*(n+5):assert L[0]==3*(5+2*n)
   tally=[cnt+f for cnt,f in zip(tally,flags)]
   for k,v in enumerate(flags):
    if v and first[k]==None:first[k]=t
    if not v:latest[k]=t
   hrows.append((law,s,t,*L,*map(int,flags),*(len(v[1])for v in clocks)))
   xs=[y for _,y in steps]
  info={'law':law,'sign':s,'final_step':M,'L':L,'matched':tally,'first_agreement':first,'last_mismatch':latest}
  print(info,flush=True);stats['cases'].append(info)
  for i,w in enumerate(W):
   for _ in range(M+1):xs[i]=dense.step(xs[i],-s)[1]
   assert label(xs[i])==label(dense.parse(w)) and proof.match(proof.enc(xs[i]),w)
   tests.append([law,s,w,M+1,1])
 table('reverse_check.csv','law sign word steps returned',tests)
 table('trajectories.csv','law sign t A Ax B Bx geomA slotsA clocksA actionsA geomB slotsB clocksB actionsB JA JAx JB JBx',hrows)
 table('prefix.csv','law sign t case word ports T E I',shots)
 (out/'twins.json').write_text(json.dumps(stats,indent=2)+'\n')
if __name__=='__main__':
 classify();ensemble();run()
