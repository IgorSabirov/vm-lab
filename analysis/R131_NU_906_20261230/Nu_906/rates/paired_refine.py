"""Supplementary convergence test, PRIMAT only. No edits to the archived cases."""
from concurrent.futures import ProcessPoolExecutor
import os, csv
from paired_replay import replay, SETS, DEST
def run(job):
    name,rtol=job
    row,traj=replay(name,dict(rtol=rtol,atol_primat=rtol*1.e-6))
    return dict(rtol=rtol,atol=rtol*1.e-6,**row)
if __name__=='__main__':
    names=[k for k in SETS if k.startswith('dd')]
    jobs=[(k,r)for r in [3.e-10,3.e-11]for k in names]
    with ProcessPoolExecutor(int(os.getenv('PAIRED_JOBS','2')))as pool:
        results=[]
        for v in pool.map(run,jobs):
            print(v['rtol'],v['case'],v['method'],v['nfev'],flush=True)
            results.append(v)
    with (DEST/'pair_refine.csv').open('w',newline='')as f:
        w=csv.DictWriter(f,list(results[0]),lineterminator='\n');w.writeheader();w.writerows(results)
