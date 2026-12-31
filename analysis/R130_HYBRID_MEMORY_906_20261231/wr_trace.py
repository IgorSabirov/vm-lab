"""Diagnostic chosen after the W/R experiment. Earliest dE with matched flags and exchanges."""
from hybrid_memory import *
import gzip
sys.path.insert(0,str(ROOT/'mechanics'))
import crystal
cases=list(rows(JW/'synch'/'witness_pair.csv'))
fields='s rate id t branch R N_before N_after d E I W exchange A1_colour partner B_colour radial_sign active_word'.split()
traces=[]
counts=[]
for s in [-1,1]:
 for rate in [1024,2048]:
    with gzip.open(ROOT/'build'/f'wr_{s:+d}_{rate}.csv.gz','rt') as f:
        matched=[(a,b) for a,b in zip(rows(ROOT/'build'/'projection.csv'),csv.DictReader(f),strict=True)
              if not a['first_W'] and int(b['on_E'])>0 and not int(b['on_exchange']) and not int(b['on_W'])]
    a,b=min(matched,key=lambda p:(int(p[1]['on_E']),int(p[0]['id'])))
    assert a['id']==b['id']
    n=int(a['id']);r=cases[n-1]
    counts.append([s,rate,len(matched),n,b['on_E']])
    for read in [False,True]:
        paths=[]
        for branch,z in zip(['00','11'],prepared(r)):
            path=();seen=[]
            for t in range(1,25):
                N=len(z)
                used=z if s<0 else bare(z,s)[0]
                (name,c),(tag,colour)=next(u for u in used if u[0][0]=='A1')
                z,path,(ops,E,on,ex)=coupled(z,s,path,rate,read,crystal.evolve)
                rad=crystal.evolve(s,rate,path)[3]
                seen.append((E,on,ex))
                traces.append([s,rate,n,t,branch,int(read),N,len(z),s*(len(z)-N),E,
                    ' '.join('/'.join(p) for p in ops) or '-',on,int(ex),c,tag,colour,
                    (1 if rad>0 else -1 if rad<0 else 0),G.show(used)])
            paths.append(seen)
        first=next((k for k,(u,v) in enumerate(zip(*paths),1) if u[0]!=v[0]),0)
        assert all(u[1:]==v[1:] for u,v in zip(*paths)) and first==(int(b['on_E']) if read else 0)
for name,head,lines in [('wr_examples',fields,traces),('wr_matched','s rate cases example_id first_E'.split(),counts)]:
    with open(ROOT/'results'/(name+'.csv'),'w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(head);w.writerows(lines)
