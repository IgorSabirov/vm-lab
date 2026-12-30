"""Retrospective discovery restricted to predecessors of the six-pattern family."""
import twins as t
from itertools import product
from collections import defaultdict
t.dense.law='G'
S=[''.join(q) for q in product(t.proof.words(0),repeat=3)]
witness=[];rows=[]
for depth in range(1,7):
 S=[t.proof.enc(t.dense.step(t.dense.parse(w),-1)[1]) for w in S]
 sets=defaultdict(set)
 for w in S:
  sets[''.join(sorted(w))].update(t.rot(w,i) for i in range(len(w)))
 for h,X in sorted(sets.items()):
  if len(X)<len(h)*2:continue
  by=defaultdict(list)
  for w in sorted(X):
   g=t.shape(w)
   if g==t.canon(g) and w not in (w+w)[1:-1]:by[g].append(w)
  for g,ws in sorted(by.items()):
   if len(ws)<2:continue
   for w in ws:
    choices=[v for v in X if not t.proof.match(t.shape(v),g)]
    if not choices:continue
    dist,v=min((sum(i!=j for i,j in zip(w,v)),v) for v in choices)
    rows.append([depth,h,g,w,dist,v])
    for j in range(len(w)):
     for y in sorted(x for x in choices if t.rot(x,j)[8:]==t.rot(w,j)[8:]):
      witness.append((depth,h,g,w,j,y))
assert t.base[0] in [r[3]for r in witness] and t.base[1] in [r[3]for r in witness]
t.table('discovery.csv','depth multiset geometry start min_changed nearest_target',rows)
t.table('candidates.csv','depth multiset geometry start position target',witness)
print('candidate intervals',len(witness))
