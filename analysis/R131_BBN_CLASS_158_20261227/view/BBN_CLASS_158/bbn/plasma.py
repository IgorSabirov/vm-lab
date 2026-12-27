"""Extract a LINX plasma table using the unmodified coefficient routine in #266."""
from pathlib import Path
import sys
source=Path(sys.argv[1]).resolve()
dest=Path(sys.argv[2]).resolve()
body=source.read_text()
assert body.count('def fast_segment(')==1
head=body.split('def fast_segment(')[0]
ctx={'__file__':str(source),'__name__':'plasma'}
exec(compile(head,str(source),'exec'),ctx)
run=ctx['run']
import numpy as np
np.savez_compressed(dest,x=ctx['xx'],coeff=np.c_[ctx['zz'][:,:3],ctx['fac']],norm=ctx['norm'],
                    T0=run.T_START,T1=run.T_END)
print(dest,run.T_START,run.T_END,ctx['norm'])
