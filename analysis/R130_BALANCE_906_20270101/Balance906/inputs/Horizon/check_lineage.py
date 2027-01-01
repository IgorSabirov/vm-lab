"""Verify the frozen input tree, inherited code, geometry controls and expanded CSV."""
import hashlib
import json
from pathlib import Path
import sys
import subprocess
import argparse
import ast

HERE = Path(__file__).resolve().parent
LAB = HERE / 'Horizon906'
sys.dont_write_bytecode = True
sys.path.insert(0, str(LAB / 'src'))
import rings as R

if not __debug__:
    raise RuntimeError('Assertions required')


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_inputs(meta):
    manifest = LAB / 'SHA256SUMS.json'
    assert digest(manifest) == meta['archive']['manifest_sha256']
    assert len(read(manifest)['files']) + 1 == meta['archive']['files'] == 24
    subprocess.run([sys.executable, '-B', str(LAB/'check_manifest.py'), 'verify', str(LAB)], check=True)
    links = {}
    for link in meta['published_sources']:
        if 'local' in link:
            raw = (HERE / link['local']).read_bytes()
            blob = hashlib.sha1(f'blob {len(raw)}\0'.encode() + raw).hexdigest()
            assert blob == link['git_blob'], link['key']
            links[link['key']] = blob
    assert set(links) == {'Zero-names', 'Zero-DQ', 'Vacuum-names'}
    assert links['Zero-names'] == links['Vacuum-names']
    for path, sha in meta['source_chain']['verified_members'].items():
        assert digest(LAB / 'src' / Path(path).name) == sha
    ancestor = next(s for s in meta['published_sources'] if s['key']=='R130-named')
    engine = (LAB / 'src' / 'Hybrid_906.py').read_text(encoding='utf-8')
    fn = {f.name: f for f in ast.parse(engine).body if isinstance(f, ast.FunctionDef)}
    block = '\n'.join(engine.splitlines()[fn['left'].lineno-1:fn['backward'].end_lineno])
    assert hashlib.sha256(block.encode()).hexdigest() == ancestor['block_sha256']
    print('Inherited Git blobs verified:', links, flush=True)


def check_geometry():
    cases = read(LAB / 'results' / 'geometry.json')['arbitrary']
    assert [row['L']+1 for row in cases] == [*range(2,34),65,129,257]
    for row in cases:
        n = row['L'] + 1
        g = '2' + '0'*(n-2) + '1'
        x = '4' + '6'*(n-2) + '8'
        y = x[:-1] + '4'
        for sign, key in [(1,'plus'),(-1,'minus')]:
            # Remove the lower obstruction while leaving the upper word unchanged.
            upper, lower = R.step((R.read(g), (0,)*n), sign)
            assert len(upper) == n - sign and not any(lower)
            assert row[key][0] == [0,n,n,g,x,g,y]
            end = row[key][-1]
            assert end[:3] == [n*(1+n%2) if sign == 1 else -1, n+1, n]
            assert row[key][-2][1:3] == [n,n]
    print('Free versus blocked geometry: 35 lengths, both signs', flush=True)


def verify_csv(path, ref):
    sha = hashlib.sha256()
    rows = 0
    with path.open('rb') as src:
        for chunk in iter(lambda: src.read(1048576), b''):
            sha.update(chunk)
            rows += chunk.count(b'\n')
    assert path.stat().st_size == ref['bytes'] and rows == ref['rows'] + 1
    assert sha.hexdigest() == ref['sha256']
    print('Verified CSV:', rows - 1, 'data rows, SHA-256', sha.hexdigest(), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--csv', type=Path)
    opt = parser.parse_args()
    meta = read(HERE/'sources.json')
    verify_inputs(meta)
    check_geometry()
    if opt.csv:
        verify_csv(opt.csv, meta['expanded'])
