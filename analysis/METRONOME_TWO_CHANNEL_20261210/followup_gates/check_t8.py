from pathlib import Path
import csv,sys
from collections import defaultdict,Counter
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'src/named'))
from gate import make_ring,transport,evaluate
def normalize(ring,phase):
    j=min(range(len(ring.sites)),key=lambda i:ring.sites[i]);o=ring.sites[j];parts=[str(phase)]
    for offset in range(len(ring.sites)):
        k=(j+offset)%len(ring.sites);v=ring.sites[k]
        parts.append(','.join(map(str,(*(a-b for a,b in zip(v,o)),ring.named[k][1]))))
    return ';'.join(parts)
def read(table):
    with (root/'results'/table).open() as f:return list(csv.DictReader(f))
nodes=read('preimage_nodes.csv')
keys={int(n['id']):n['key'] for n in nodes}
parents=defaultdict(set)
for e in read('preimage_edges.csv'):parents[int(e['target'])].add(keys[int(e['parent'])])
for n in nodes:
    phase,*fields=n['key'].split(';');phase=int(phase)
    parsed=[list(map(int,f.split(','))) for f in fields]
    ring=make_ring([v[3] for v in parsed],tuple(tuple(v[:3]) for v in parsed),0)
    mid=transport(ring,phase,True)
    actual={normalize(pr,1-phase) for pr in evaluate(mid)[1]['free_plus']}
    assert actual==parents[int(n['id'])], n['id']
print('Verified complete predecessor sets for',len(nodes),'states.')
