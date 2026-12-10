"""Per-manifold summary, exact staggered graph map, and raw four-step path ledger."""
import csv
from itertools import permutations
from fractions import Fraction
import numpy as np
from orders import OUT,levels,evaluate,adjacency,signature,energy,q
from channels import example


def main():
    stats=[];paths=[]
    for L in (8,12,16,20,24):
        both=levels(L)
        stagger=sum(1<<b for b in range(1,L,2))
        lower=both[0][1];upper=both[1][1]
        assert {y^stagger for y in lower}==set(upper)
        for y in lower:
            a,b,c=signature(y,L)
            assert signature(y^stagger,L)==(b,a,2-c)
        aligned=[y^stagger for y in lower]
        assert (adjacency(L,lower,lower)!=adjacency(L,aligned,aligned)).nnz==0
        for level,(E,P) in enumerate(both):
            vals=evaluate(L,E,P); (a,d,k3,k4),raw3,raw4,_,_,_,_,Z,k=vals
            n=sum(signature(y,L)[:2]==(1,1) for y in P)
            def fro(M):
                return np.linalg.norm(M[:n,n:].toarray())
            reduced=Z[:,:k].T@(k4@Z[:,k:])
            stats.append((L,level,E/q,len(P),fro(raw3),fro(k3),fro(raw4),fro(k4),np.linalg.norm(reduced)))
            if L!=12: continue
            ex=example(L,E,P,vals)
            x0=ex['first'];target=ex['second']
            assert (x0^target).bit_count()==4
            flips=[j for j in range(L) if ((x0^target)>>j)&1]
            for ordering in permutations(flips):
                y=x0;seq=[];den=[]
                for b in ordering[:3]:
                    y^=1<<b
                    seq.append(signature(y,L));den.append(Fraction(E-energy(y,L),q))
                val=1/(den[0]*den[1]*den[2]) if all(den) else None
                paths.append((level,x0,target,str(ordering),str(seq),','.join(map(str,den)),str(val) if val is not None else 'returns to P'))
    for filename,header,data in [('cross.csv',('L','upper','E0','dim','Q3_norm','K3_norm','Q4_norm','K4_norm','kernel_K4_norm'),stats),
                                ('paths_L12.csv',('upper','initial_bits','final_bits','flips','intermediate_signatures','denominators','Q_path_amplitude'),paths)]:
        with (OUT/filename).open('w',newline='') as f:
            w=csv.writer(f);w.writerow(header);w.writerows(data)

if __name__=='__main__': main()
