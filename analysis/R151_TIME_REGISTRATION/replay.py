"""Run the 13 supplied Python cells separately, retaining historical failures."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

ROOT = Path(__file__).resolve().parent
RAW = (ROOT/'INPUT.txt').read_bytes()
assert hashlib.sha256(RAW).hexdigest() == '98b1ecda6eaccc1868ec65dd24270534acfeaa892b37f52733a2e09aae0fa9b0'
LINES = RAW.decode().split('\n')
CELLS = [(3,105,108),(109,133,136),(137,168,174),(175,245,264),(265,331,356),
         (357,425,463),(464,542,560),(561,620,640),(641,708,729),(730,786,798),
         (799,874,877),(878,939,948),(949,961,966)]


def run(cell):
    first,marker,last=cell
    assert LINES[marker-1]=='# Result'
    script='\n'.join(LINES[first-1:marker-1])
    historical='\n'.join(LINES[marker:last]).strip()
    env={**os.environ,'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1',
         'MKL_NUM_THREADS':'1','PYTHONHASHSEED':'0','PYTHONUNBUFFERED':'1'}
    try:
        p=subprocess.run([sys.executable,'-I','-u','-'],input=script,text=True,
                         capture_output=True,env=env,timeout=65)
        status='ok' if p.returncode==0 else 'error'
        output=p.stdout.strip()
        diagnostic=p.stderr.strip().splitlines()[-1:] if p.stderr else []
    except subprocess.TimeoutExpired as exc:
        output=(exc.stdout or b'').decode().strip()
        status='timeout_65s'
        diagnostic=[]
    return dict(code_LF=[first,marker-1],historical_output_LF=[marker+1,last],
                historical_error='execute error' in historical.lower(),
                historical_timeout='Timeout.' in historical, status=status,
                exact_stdout=historical==output,stdout=output,diagnostic=diagnostic)

if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=3) as pool:
        print(json.dumps(list(pool.map(run,CELLS)),ensure_ascii=False,indent=2))
