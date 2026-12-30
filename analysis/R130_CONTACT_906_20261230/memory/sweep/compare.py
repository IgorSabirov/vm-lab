"""Trajectory comparison from radial velocities. No LAMMPS import required."""
import csv,sys
from collections import Counter
from pathlib import Path
from rings import tick,shots,name,canon,advance
def run(folder,seed,s):
 with (folder/f'tree_{seed}_{s}.csv').open() as f:
  nodes={int(x['prefix']):x for x in csv.DictReader(f)}
 assert all(int(r['k'])==i.bit_length() for i,r in nodes.items())
 velocity={i:float(r['d']) for i,r in nodes.items()}
 uses=Counter()
 active=Counter()
 def path(z,j,mode):
  state=1
  trace=[]
  for k in range(1,17):
   idx=state if mode=='both' else 1<<(k-1)
   d=velocity.get(idx,0)
   if mode=='both':uses[idx]+=1
   read=mode!='free' and (d if mode=='read' else -s*d)<0
   z,(ns,nm,events),a=tick(z,s,j,read)
   # Fine tree may skip suffixes with no further eligible encounter.
   assert idx in nodes or (not a and folder.name=='fine' and mode=='both')
   if a and mode=='both':active[idx]+=1
   state=2*state+a
   trace.append((z,(ns,nm),events,a,int(read and a),idx))
  return trace
 with (folder/f'cases_{seed}_{s}.csv').open('w') as f:
  out=csv.writer(f,lineterminator='\n')
  out.writerow('seed sign pattern start port writes swaps comparator word_k act_k geom_k length_k both_length other_length sign_prefix prev_writes w_bits r_bits control_r_bits'.split())
  for p,w,j in shots():
   a=path(w,j,'both')
   writes=sum(x[3] for x in a)
   swaps=sum(x[4] for x in a)
   read=path(w,j,'read')
   for mode,b in [('free',path(w,j,'free')),('read',read),('sham',read if s<0 else path(w,j,'sham'))]:
    def first(cond):return next((k for k,(x,y) in enumerate(zip(a,b),1) if cond(x,y)),0)
    wc=first(lambda x,y:x[0]!=y[0] and canon(x[0])!=canon(y[0]))
    ac=first(lambda x,y:x[2]!=y[2])
    gc=first(lambda x,y:x[1]!=y[1])
    lc=first(lambda x,y:len(x[0])!=len(y[0]))
    assert (not ac or wc and ac>=wc) and (not gc or ac and gc>=ac) and (not lc or gc and lc>=gc)
    assert wc==first(lambda x,y:x[4]!=y[4])
    idx=a[wc-1][5] if wc else ''
    prev=idx.bit_count()-1 if wc else ''
    if mode=='sham' and wc:assert prev>=1 and wc>=2
    if s>0 and ac:assert ac>wc
    def mask(trace,i):
     return '%04X'%sum(x[i]<<k for k,x in enumerate(trace))
    out.writerow([seed,s,p,name(w),j,writes,swaps,mode,wc,ac,gc,lc,len(a[lc-1][0]) if lc else '',len(b[lc-1][0]) if lc else '',idx,prev,mask(a,3),mask(a,4),mask(b,4)])
 for i,r in nodes.items():assert int(r['count'])==uses[i]
 assert set(active)<=set(nodes)
 gap=min(float(n['gap']) for n in nodes.values())
 lo=min(abs(velocity[i]) for i in active)
 arg=min(active,key=lambda i:abs(velocity[i]))
 print(seed,s,'prefixes',len(nodes),'active',len(active),'uses',active.total(),'min d',lo,'argmin',arg,'min gap',gap,flush=True)
 with (folder/f'checks_{seed}_{s}.csv').open('w') as f:
  w=csv.writer(f,lineterminator='\n')
  w.writerow('seed sign nodes active_nodes active_cases min_abs_d prefix_min min_gap'.split())
  w.writerow([seed,s,len(nodes),len(active),active.total(),lo,arg,gap])
if __name__=='__main__':run(Path(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]))
