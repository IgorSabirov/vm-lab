"""No command-line parameters. Read just the shuffled terminal states on stdin."""
import json
import os
from pathlib import Path
import sys

# Keep UCX / LAMMPS diagnostics on stderr, including direct writes to fd 1.
if __name__=='__main__':
    channel=os.fdopen(os.dup(1),'w')
    os.dup2(2,1)

ROOT=Path(__file__).resolve().parents[1]
ALLOWED={ROOT/p for p in ('loop/loop.py','loop/dense.py','md/sim.py','md/lj.in')}
def audit(event,args):
    # A Python-level guard against accidental input from this result package.
    if event=='open' and isinstance(args[0],(str,bytes,os.PathLike)):
        p=Path(os.fsdecode(args[0])).resolve()
        if ROOT in p.parents and p not in ALLOWED:
            raise PermissionError(f'Unexpected input in package: {p}')
sys.addaudithook(audit)
sys.path.insert(0,str(ROOT/'loop'))
import loop as law
import numpy as np

def invert(block):
    assert set(block)=={'z','x','v','direction','mode'}
    sign,mode=block['direction'],block['mode']
    assert sign in (-1,1) and mode in law.modes
    z=[tuple(t) for t in block['z']]
    x,v=(np.asarray(block[k],dtype=np.float64) for k in ('x','v'))
    assert x.shape==v.shape==(256,3)
    states=[]
    md=law.MD(1/1024)
    try:
        for _ in range(16):
            z,x,v,record=law.tick(md,z,x,v,sign,*law.modes[mode])
            states.append((z,x.tolist(),v.tolist(),record))
    finally:
        md.close()
    return states

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==1
    count=0
    for line in sys.stdin:
        print(json.dumps(invert(json.loads(line)),allow_nan=False),file=channel)
        count+=1
    channel.close()
    assert count==32
