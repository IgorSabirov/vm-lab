import csv,sys
sys.path.insert(0,'raw/discovery/split_release/laws')
import induct as a
a.setlaw('G')
prefix="full_" if len(sys.argv)>1 else ""
rows=iter(csv.DictReader(open('results/'+prefix+'coordinates.csv')))
for r in csv.DictReader(open('results/'+prefix+'affine.csv')):
 w=r['word'];s=int(r['sign']);p,z=a.start(w,s)
 t=0
 for key in ('anchor_step','block_steps'):
  for j in range(int(r[key])):
   dt,z,_=a.tick(z,p,s);t+=dt
  c=next(rows)
  assert (w,s,t)==(c['word'],int(c['sign']),int(c['t']))
  assert z==(int(c['n']),tuple(map(int,c['positions'].split())),tuple(map(int,c['colors'])))
assert not list(rows)
print('All certificate boundaries match.')
