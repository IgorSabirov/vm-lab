"""Re-integrate P2 and P3 and compare at two angular truncations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import numpy as np
from observables import pack,read,sampled,relat,constraints,KS
from slip_runs import HERE,execute


def run(binaries,root,jobs):
    native,control,fade=[p.resolve() for p in binaries]
    root.mkdir(parents=True,exist_ok=False)
    base=(HERE/'inputs/r05_fine.ini').read_text()+'\ntol_perturb_integration = 2e-06\ngauge = synchronous\n'
    cases=[('fluid',native,base+'idr_nature = fluid\n')]
    for order in (17,35):
        ini=base+f'l_max_idr = {order}\n'
        for name,binpath in [('native',native),('keep',control),('fade',fade)]:
            cases.append((f'{name}{order}',binpath,ini))
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        status=list(pool.map(lambda row:execute(row[0],row[1],root,row[2]),cases))
    if any(status): raise RuntimeError(status)


def analyse(archive):
    data,meta=read(archive)
    out={}
    for candidate,reference in [('fluid','native17'),('fluid','native35'),('native35','native17'),
                                ('fade17','keep17'),('fade35','keep35'),('keep17','native17'),('keep35','native35')]:
        v,r=data[candidate],data[reference]
        def same_file(suffix):
            key,=(s for s in meta[candidate] if s.endswith(suffix))
            return meta[candidate][key]==meta[reference][key]
        out[candidate+'_vs_'+reference]=dict(pk_pct=relat(sampled(v,KS),sampled(r,KS)),
                    constraints=[constraints(v,i) for i in range(2)],
                    shear_idr_max=[float(np.max(np.abs(v[f'mode{i}'][:,-1]))) for i in range(2)],
                    background_identical=same_file('background.dat'),thermodynamics_identical=same_file('thermodynamics.dat'))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',nargs=4,type=Path,metavar=('NATIVE','KEEP','FADE','NEW_OUTPUT'))
    p.add_argument('--jobs',type=int,default=1)
    p.add_argument('--collect',type=Path);p.add_argument('--archive',type=Path,default=Path('angular_samples.zip'))
    a=p.parse_args()
    if a.run: run(a.run[:3],a.run[3],a.jobs)
    if a.run or a.collect: pack(a.collect or a.run[3],a.archive,True)
    print(json.dumps(analyse(a.archive),indent=2))
