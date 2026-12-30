"""Forward pass in each prescribed direction. Only endpoint records go to stdout."""
import itertools
import json
import os
from pathlib import Path
import secrets
import sys

# Keep UCX / LAMMPS diagnostics on stderr, including direct writes to fd 1.
if __name__=='__main__':
    channel=os.fdopen(os.dup(1),'w')
    os.dup2(2,1)

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'loop'))
import loop as law

def blocks():
    for seed,sign,start,mode in itertools.product((90600,90601),(1,-1),
                                                  ('7BC','46980'),law.modes):
        z=law.dense.parse(start)
        x,v=law.init(seed,1,1)
        md=law.MD(1/1024)
        try:
            md.reset(x,v)
            states=[(z,x.tolist(),v.tolist(),None)]
            for _ in range(16):
                z,x,v,record=law.tick(md,z,x,v,sign,*law.modes[mode])
                states.append((z,x.tolist(),v.tolist(),record))
        finally:
            md.close()
        # No references to the list of target states in the transmitted object.
        end=dict(z=z,x=x.tolist(),v=v.tolist(),direction=-sign,mode=mode)
        yield end,dict(seed=seed,sign=sign,start=start,mode=mode,states=states)

if __name__=='__main__':
    assert __debug__
    items=list(blocks())
    assert len(items)==32
    secrets.SystemRandom().shuffle(items)
    with Path(sys.argv[1]).open('x') as held:
        for endpoint,reference in items:
            print(json.dumps(reference,allow_nan=False),file=held)
            print(json.dumps(endpoint,allow_nan=False),file=channel)
    channel.close()
