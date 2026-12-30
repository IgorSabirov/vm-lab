"""Check the release using the Python standard library, without changing source files."""
import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
PKG = ROOT / 'Slice_906'


def require(ok, reason):
    if not ok:
        raise SystemExit(reason)


def run(*args):
    subprocess.run([sys.executable, '-B', *args], cwd=PKG, check=True)


for line in (ROOT / 'SHA256SUMS').read_text(encoding='utf-8').splitlines():
    digest, name = line.split(None, 1)
    require(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)

paths = {p.relative_to(ROOT).as_posix() for p in PKG.rglob('*') if p.is_file()}
with zipfile.ZipFile(ROOT / 'archive' / 'Slice_906.zip') as z:
    require(len(z.namelist()) == len(paths) == 56 and set(z.namelist()) == paths,
            'Expanded paths differ from archive')
    for path in sorted(paths):
        require(z.read(path) == (ROOT / path).read_bytes(), path)
with zipfile.ZipFile(PKG / 'Tail_906.zip') as z:
    require(len(z.namelist()) == 524 and z.testzip() is None, 'Nested Tail archive')

run(PKG / 'check_manifest.py', 'verify', PKG)
with tempfile.TemporaryDirectory() as tmp:
    html = Path(tmp) / 'report.html'
    run(PKG / 'render.py', html)
    require(html.read_bytes() == (PKG / 'Slice_906.html').read_bytes(), 'HTML mismatch')
with (PKG / 'data' / 'checks.csv').open(encoding='utf-8') as stream:
    rows = list(csv.DictReader(stream))
    require(len(rows) == 24 and all(r['ok'] == '1' and
            abs(float(r['measured']) - float(r['reference'])) <= float(r['tol'])
            for r in rows), 'Archived checks outside tolerance')
print('PASS | ZIP and tree 56/56 | Tail 524/524 | HTML | archived comparisons 24/24')
