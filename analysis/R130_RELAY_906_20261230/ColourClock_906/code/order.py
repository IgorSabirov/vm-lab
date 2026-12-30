"""Recover the four ordered colour pairs on E22. Never use the colours as the matching key."""
from clocks import *
from measure import write
def data(w):
 ev=[]
 for sign in (-1,1):
    z=dense.parse(w);count=0
    for t in range(100):
        y,z=dense.step(z,sign)
        if any(i==j==2 for i,j,x,b in marks(y,sign)):
            a,b=tagged(y);ev.append(((t if sign>0 else -1-t),a[2]+b[2]))
            count+=1
            if count==2:break
    assert count==2
 tt,cc=zip(*sorted(ev))
 def diff(x):return tuple(b-a for a,b in zip(x,x[1:]))
 return tt,diff(tt),diff(diff(tt)),cc
def run(D):
 v={w:data(w)for w in words};out=[];groups=[];named=[]
 for P in [pool,words]:
    for k,label in enumerate(['time','gap','Delta2']):
       g=defaultdict(list)
       for w in P:g[v[w][k]].append(w)
       good=0;exact=0
       for key,c in g.items():
           good+=len(c)*int(len({v[w][3] for w in c})==1)
           exact+=int(len(c)==1)
           if label=='time'and len({v[w][3]for w in c})==1:
              named.append([len(P),' '.join(map(str,key)),' '.join(c),' '.join(v[c[0]][3])])
       groups.append([len(P),label,len(g),exact,good])
       for w in ['7BC','B7C']:
           c=g[v[w][k]];h=Counter(' '.join(v[x][3])for x in c)
           out.append([len(P),w,label,' '.join(map(str,v[w][k])),len(c),len(h),' '.join(v[w][3]),' | '.join(f'{t} x{n}'for t,n in sorted(h.items()))])
 write(D,'named','pool times compatible_words recovered_sequence',named)
 write(D,'order','pool word readout input starts sequences truth all_sequences',out)
 write(D,'order_groups','pool readout classes unique_start unique_sequence',groups)
if __name__=='__main__':run(Path(sys.argv[1]))
