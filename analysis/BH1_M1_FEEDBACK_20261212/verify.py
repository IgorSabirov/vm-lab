"""Audit preserved data without running new physical simulations."""
from pathlib import Path
import csv
import hashlib
import tempfile
import os
import subprocess as sp
import sys

if not __debug__:
    sys.exit('Please run without -O')
root = Path(__file__).resolve().parent
os.chdir(root)
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'


def execute(script, *args):
    sp.run([sys.executable, '-B', script, *args], check=True)


def check_sums(path):
    for line in path.read_text().splitlines():
        sha, name = line.split(maxsplit=1)
        if hashlib.sha256((path.parent / name).read_bytes()).hexdigest() != sha:
            raise ValueError(f'checksum mismatch in {path} for {name}')


check_sums(root / 'SHA256SUMS')
from restore import restore
tmp = tempfile.TemporaryDirectory()
root = Path(tmp.name) / 'data'
restore(root)
os.chdir(root)
for project in ['BH1_Dyer','BH1_ports','BH1_M1','M1_LOOP','M1_64']:
    execute(f'{project}/check_manifest.py', 'verify', project)
    for path in (root / project).glob('*.sha256'):
        check_sums(path)
execute('BH1_M1/code/verify.py', 'BH1_M1')
execute('M1_LOOP/verify.py', 'M1_LOOP/results')
execute('M1_64/verify64.py', 'M1_64')
for file in ['meter.cpp','data/data.csv']:
    a = root / 'M1_NOW' / file
    b = root / 'M1_LOOP/base' / ('expected.csv' if file.endswith('.csv') else file)
    assert a.read_bytes() == b.read_bytes(), file
for f in (root / 'M1_64/original').iterdir():
    candidates = [root / 'M1_LOOP' / part / f.name for part in ('','results','series')]
    assert any(g.is_file() and g.read_bytes()==f.read_bytes() for g in candidates), f.name
with open('M1_64/results/ticks.csv') as t:
    data = [v for v in csv.DictReader(t) if v['N']=='8192' and v['test']=='main']
for case in ['AC','CA','AA','CC']:
    rows = [v for v in data if v['case']==case]
    assert len(rows)==64 and [int(float(r['tick'])) for r in rows]==list(range(7,71))
    for x,y in zip(rows,rows[1:]):
        assert x['v']==y['v_start'] and x['alpha']==y['alpha_start']
print('Six packages, inter-stage inputs and all 4 x 64 main intervals verified.')
os.chdir(Path(__file__).resolve().parent)
tmp.cleanup()
execute('traces.py')
