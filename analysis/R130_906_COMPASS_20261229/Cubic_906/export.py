"""Materialize event times and nonzero probabilities from Cubic_906, without changing the law."""
import csv, sys
from pathlib import Path
from itertools import product
from multiprocessing import Pool
import Cubic_906 as cube
if not __debug__: raise RuntimeError("Run with assertions enabled.")

def group(job):
    law,m=job
    cases=[]
    for i,j,k in product(range(m),repeat=3):
        h,tp=cube.calc(m,i,j,k,law)
        tm=td=None
        if law!='G':
            tm=cube.inv(m,i,j,k,law)
            td=min(t for t in h if t>tp)
            d=2*m+2*i
            e=4*m+j
            f=7*m+k
            assert (tp,tm,td)==(d+1,18*m-d-e-f+1,d+e+1)
            assert ((tp-2*m-1)//2,td-tp-4*m,7*m+2-tp-tm-(td-tp-4*m))==(i,j,k)
            q='1/4' if law=='joint' else '1/8'
            assert h=={d:'1',tp:('1/2' if law=='joint' else '1/4'),td:q,d+f+1:q}
        cases.append([law,m,i,j,k,tp,tm,td,' '.join(f'{t}={x}' for t,x in h.items())])
    assert len({row[-1] for row in cases})==m**3
    counts=[len({tuple(row[5:n]) for row in cases}) for n in [6,7,8]]
    if law=='G':counts=['-']*3
    else:assert counts==[m,m*(2*m-1),m**3]
    return cases,' '.join(map(str,[law,m,*counts,len(cases)]))

if __name__=='__main__':
    cube.check_local()
    summaries=['law m Tplus pair triple D_profiles']
    with Pool(4) as pool,Path(sys.argv[1]).open('x',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('law m i j k Tplus Tminus TD D_nonzero'.split())
        for rows,summary in pool.map(group,((law,m) for m in range(1,6) for law in ('G','joint','plus','minus'))):
            summaries.append(summary)
            w.writerows(rows)
    assert '\n'.join(summaries)+'\n'==Path(__file__).with_name('summary.txt').read_text()
    print('900 starts, 20 groups, all rows match the saved summary.')

