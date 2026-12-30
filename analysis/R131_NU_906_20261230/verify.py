"""Check the published Nu_906 archive, expanded tree, inventories and report."""
import hashlib
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PKG = ROOT / 'Nu_906'
for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
    sha, name = line.split(None, 1)
    if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != sha:
        raise SystemExit('Digest mismatch for ' + name)
paths = {p.relative_to(ROOT).as_posix() for p in PKG.rglob('*') if p.is_file()}
with zipfile.ZipFile(ROOT / 'archive/Nu_906.zip') as z:
    if len(paths) != 465 or len(z.namelist()) != len(paths) or set(z.namelist()) != paths:
        raise SystemExit('ZIP and expanded paths differ')
    for name in sorted(paths):
        if (ROOT / name).read_bytes() != z.read(name):
            raise SystemExit('Data mismatch for ' + name)
for sub in (PKG, PKG / 'rates'):
    subprocess.run([sys.executable, '-B', sub / 'check_manifest.py', 'verify', sub], check=True)
if len(list((PKG / 'results').iterdir())) != 20:
    raise SystemExit('Expected 20 Nu_906 outputs')
print('PASS | ZIP and tree 465/465 | Rates_906 374/374 | Nu_906 outputs 20')
