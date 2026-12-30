"""Run three separate Python interpreters. Exchange endpoints by redirected stdio."""
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    assert __debug__
    if hasattr(os,'sched_getaffinity'):
        os.sched_setaffinity(0,sorted(os.sched_getaffinity(0))[:2])
    for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:
        os.environ[k]='1'
    subprocess.run(['sha256sum','-c','FIXED.sha256'],cwd=HERE.parent,check=True)
    with TemporaryDirectory(dir=HERE) as tmp:
        base=Path(tmp)
        held=base/'held'
        ends=base/'endpoints'
        back=base/'back'
        wd=base/'empty'
        wd.mkdir()
        py=[sys.executable,'-B']
        print('1/3 outbound',flush=True)
        with ends.open('xb') as f:
            subprocess.run([*py,HERE/'outbound.py',held],cwd=base,stdout=f,check=True)
        print('2/3 return',flush=True)
        with ends.open('rb') as src,back.open('xb') as dst:
            subprocess.run([*py,HERE/'return_only.py'],cwd=wd,stdin=src,stdout=dst,check=True)
        print('3/3 comparison',flush=True)
        subprocess.run([*py,HERE/'compare.py',held,back],cwd=base,check=True)
