"""Regenerate the observations in a temporary directory and compare every table."""
import csv
import os
from pathlib import Path
from test_observations import comparison
import sys,subprocess,tempfile
root=Path(__file__).resolve().parent
env=dict(os.environ)
env.pop('PYTHONOPTIMIZE',None)
def run(args):
    return subprocess.run([sys.executable,'-B',*args],cwd=root,env=env,check=True,stdout=subprocess.PIPE).stdout
with tempfile.TemporaryDirectory() as directory:
    out=Path(directory)
    log=run(['check.py','--out',directory])+run(['names/probe.py',str(out/'names.csv')])
    rows=comparison()
    with (out/'memory.csv').open('w',newline='') as stream:
        w=csv.DictWriter(stream,rows[0].keys(),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    for name in ('memory.csv','summary.json','trace.csv','names.csv'):
        target=root/'names/trace.csv' if name=='names.csv' else root/'results'/name
        if (out/name).read_bytes()!=target.read_bytes():
            raise ValueError('different output: '+name)
    if log!=(root/'results/replay.txt').read_bytes():
        raise ValueError('different output: replay.txt')
    print('Reproduced all four data files and replay.txt')
run(['-m','unittest','-v','test_observations'])
