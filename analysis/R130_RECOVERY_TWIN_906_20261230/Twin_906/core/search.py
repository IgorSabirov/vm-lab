"""Finite search produces candidates only. Independent exact proofs are in local/ and core/check.py."""
from common import *
sys.path.append(str(Path('local').resolve()))
import run as loc
def at(z):
 return word(anchor(z))
def key(z):
 return lab(z),clocks(z,1)
def variants(w,t,h):
 z=move(d.parse(w),t)
 ref=z
 trail=[]
 for _ in range(h):
  trail.append(key(ref));ref=move(ref,1)
 def agrees(p):
  for val in trail:
   if key(p)!=val:return False
   p=move(p,1)
  return True
 selected=[]
 for k,(m,i,j)in enumerate(z):
  if i==None:continue
  choices=[]
  for c in (1,4,5):
   y=z[:];y[k]=(c+(m&10),i,j)
   if agrees(y):choices.append((k,y[k]))
  selected.append(choices)
 ret=[]
 for replacements in itertools.product(*selected):
  y=z[:]
  for k,v in replacements:y[k]=v
  if agrees(y):ret.append(move(y,-t))
 return ret
def binary():
 candidates=[]
 for n in range(3,7):
  opts={}
  for p in itertools.product('01',repeat=n):
   w=''.join(p)
   pos=[i for i in range(n)if w[i-1]+w[(i+1)%n]=='00']
   if pos!=[0]:continue
   sig=tuple(tuple(v)for v in loc.prof(w)),w.count('0')
   opts.setdefault(sig,[[],[]])[int(w[0])].append(w)
  for buckets in opts.values():candidates.extend(itertools.product(*buckets))
 assert ('001110','101100')in candidates
 table('layouts','binary_X binary_Y',candidates)
def motif():
 w='1A414241'
 assert any(r.startswith('4A414241 '+w+' ') for r in (out/'motif.txt').read_text().splitlines())
 p=variants(w,0,256)
 assert sorted([word(z)for z in p])==loc.forward
 rows=[]
 for t in range(10):
  rows.append([t,*[word(z)for z in p]])
  if t==6:
   assert {loc.X,loc.Y,loc.U}<=set(rows[-1])
  p=[move(z,-1)for z in p]
 table('back_motif','minus_t '+' '.join(loc.forward),rows)
 good=[]
 for z,b in zip([loc.X,loc.Y],['0','1']):
  for alt_B in [2,8,10]:
   for alt_A in (1,4,5):
    for extra in [0,1]:
     a=list(z)
     a[8]=format((int(a[8],16)&5)+alt_B,'X')
     a[10]=format(alt_A,'X')
     if extra:a.insert(11,'0')
     v=''.join(a)
     q=d.parse(v);t=d.parse(z)
     result=[]
     for j in range(7):
      result.append(int(lab(q)==lab(t)))
      if j<6:q,t=move(q,1),move(t,1)
     fit=int(any(canon(word(q))==canon(s) for s in loc.forward))
     good.append((b,alt_B,alt_A,extra,v,''.join(map(str,result)),len(q),fit))
 table('impulses','in B_bits A_bits insert word matched_to_6 length_6 family_6',good)
def longcase():
 w='B010041455'
 assert any(r.startswith('E010041455 '+w+' ') for r in (out/'filter.txt').read_text().splitlines())
 p=variants(w,96,240)
 print('variants',len(p))
 rows=[];base=next(i for i,v in enumerate(p)if at(v)==w)
 for j in range(201):
  rows.append(p)
  p=[move(z,-1)for z in p]
 eq=[i for i in range(len(p))if all(geom(r[i])==geom(r[base])for r in rows)]
 print('passive candidates',len(eq))
 hits=[]
 for j,r in enumerate(rows):
  for i,l in itertools.combinations(eq,2):
   x,y=at(r[i]),at(r[l])
   if sorted(x)!=sorted(y) or loc.prof(x)!=loc.prof(y):continue
   for k,z in enumerate(r):
    if geom(z)==geom(r[i])or sorted(at(z))!=sorted(x):continue
    hits.append([j,x,y,at(z)])
 table('longcase','minus_t X Y possible_DX',hits)
 assert any(j==111 and {x,y}=={X,Y} and z==word(systems()[2]) for j,x,y,z in hits)
 print('hits',len(hits))
if __name__=='__main__':binary();motif();longcase()
