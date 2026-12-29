"""Full torus, both time signs. Generate complete films, including one context frame per end."""
import sys,csv,gzip,io
from pathlib import Path
from collections import Counter
import vtorus as v
assert __debug__
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
def serial(ps):return ' '.join('%d.%d.%d'%s for s in sorted(ps))
def run():
    log=Counter()
    with gzip.GzipFile(str(out/'fields.csv.gz'),'wb',mtime=0)as gz,io.TextIOWrapper(gz,encoding='ascii',newline='')as tx:
        w=csv.writer(tx,lineterminator='\n')
        w.writerow('mode L phase t free_plus free_minus cells'.split())
        for mode in (1,2):
            for L in range(16,129,2):
                lib={s:v.learn(L,mode,s)for s in (1,-1)}
                for phase in (-1,0):
                    origin=v.initial(L,phase)
                    images={0:v.coloured(origin)}
                    for s in (1,-1):
                        z=origin
                        for k in range(1,2*L+2):
                            u=v.step(z,s,L,mode)
                            assert v.step(u,-s,L,mode)==z
                            log[mode,'transitions']+=1
                            images[s*k]=v.coloured(u);z=u
                    for t in sorted(images):
                        ps=images[t];counts=[]
                        if abs(t)<=2*L:
                            for s in [1,-1]:
                                parts=v.parse(ps,images[t+s],L,lib[s])
                                counts.append(len(parts) if parts is not None else -1)
                            log[mode,'main']+=1
                        else:counts=['',''];log[mode,'guards']+=1
                        w.writerow([mode,L,phase,t,*counts,serial(ps)])
    print('distinct time indices within each trajectory, t=0 counted once',sorted(log.items()))
if __name__=='__main__':run()
