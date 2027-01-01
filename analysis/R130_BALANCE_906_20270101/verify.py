"""Offline publication checks. Relative paths refer to this publication."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError('Assertions required')
ROOT = Path(__file__).resolve().parent
LAB = ROOT / 'Balance906'
meta = json.loads((ROOT / 'sources.json').read_text(encoding='utf-8'))


def digest(path):
    with path.open('rb') as f:
        h = hashlib.sha256()
        for data in iter(lambda: f.read(1048576), b''):
            h.update(data)
        return h.hexdigest()


def check_inputs():
    subprocess.run([sys.executable, '-B', 'check_manifest.py', 'verify', '.'], cwd=LAB, check=True)
    assert digest(LAB/'SHA256SUMS.json') == meta['archive']['manifest_sha256']
    assert len(json.loads((LAB/'SHA256SUMS.json').read_text())['files'])+1==meta['archive']['files']
    inputs = LAB/'inputs'
    assert digest(inputs/'statement.txt') == meta['statement_sha256']
    parent = meta['direct_parent']
    assert parent['commit'] == json.loads((LAB/'results/artifact.json').read_text())['base']['merge']
    paths = {str(f.relative_to(inputs)) for f in inputs.rglob('*') if f.is_file() and f.name!='statement.txt'}
    assert paths == set(parent['blobs'])
    for name, git_sha in parent['blobs'].items():
        raw = (inputs/name).read_bytes()
        assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==git_sha, name
    assert (LAB/'group/rings.py').read_bytes()==(inputs/'Horizon/Horizon906/src/rings.py').read_bytes()
    assert meta['generated']['words.csv']['sha256'] == json.loads((inputs/'Horizon/sources.json').read_text())['expanded']['sha256']
    print('Archived files:', meta['archive']['files'], 'Horizon inputs including workflow:', len(paths), flush=True)


def check_outputs(directory):
    for name, ref in meta['generated'].items():
        f=directory/name
        assert f.stat().st_size==ref['bytes'] and digest(f)==ref['sha256'],name
        with f.open('rb') as stream:
            assert stream.readline().decode('ascii').rstrip('\n').split(',') == ref['columns']
            rows=sum(b.count(b'\n') for b in iter(lambda:stream.read(1048576),b''))
        assert rows==ref['rows']
        print('Verified',name, rows,'rows',ref['sha256'])


check_inputs()
if len(sys.argv)==2:
    check_outputs(Path(sys.argv[1]))
elif len(sys.argv)!=1:
    raise SystemExit('usage: python3 -B verify.py [generated]')
