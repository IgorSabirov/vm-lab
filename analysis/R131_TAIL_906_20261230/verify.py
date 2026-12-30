"""Check the published Tail_906 archive, expanded tree, inventories and report."""
import hashlib
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PKG = ROOT / 'Tail_906'
for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
    sha, name = line.split(None, 1)
    if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != sha:
        raise SystemExit('Digest mismatch for ' + name)
paths = {p.relative_to(ROOT).as_posix() for p in PKG.rglob('*') if p.is_file()}
with zipfile.ZipFile(ROOT / 'archive/Tail_906.zip') as z:
    if len(paths) != 524 or len(z.namelist()) != len(paths) or set(z.namelist()) != paths:
        raise SystemExit('ZIP and expanded paths differ')
    for name in sorted(paths):
        if (ROOT / name).read_bytes() != z.read(name):
            raise SystemExit('Data mismatch for ' + name)

for sub in (PKG, PKG / 'Nu_906', PKG / 'Nu_906' / 'rates'):
    subprocess.run([sys.executable, '-B', sub / 'check_manifest.py', 'verify', sub], check=True)
expected = {'results': 14, 'rv_pairs': 9, 'rv_sense': 5, 'rv_lit': 3}
for folder, count in expected.items():
    files = [f for f in (PKG / folder).iterdir()
             if f.suffix in ('.csv', '.npz') and f.name != 'published.csv']
    if len(files) != count:
        raise SystemExit('Unexpected output count in ' + folder)
print('PASS | ZIP and tree 524/524 | nested Nu_906 465/465 | new outputs 31/31')
