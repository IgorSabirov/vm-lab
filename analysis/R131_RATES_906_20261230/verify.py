"""Verify the original Rates_906 ZIP against the published files. Python 3.10+."""
from pathlib import Path
import csv
import hashlib
import json
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parent
PKG = ROOT / 'Rates_906'


def check(cond, detail):
    if not cond:
        raise ValueError(detail)


def main():
    for line in (ROOT / 'SHA256SUMS').read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        check(hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name)
    for script in [['check_manifest.py', 'verify', '.'], ['refcheck.py']]:
        subprocess.run([sys.executable, '-B', *script], cwd=PKG, check=True)
    files = {p.relative_to(ROOT).as_posix(): p for p in PKG.rglob('*') if p.is_file()}
    with zipfile.ZipFile(ROOT / 'archive/Rates_906.zip') as z:
        check(len(files) == len(z.namelist()) == 374, 'count')
        check(set(files) == set(z.namelist()), 'ZIP paths')
        for name, path in files.items():
            check(z.read(name) == path.read_bytes(), name)
    with (PKG / 'repeat.csv').open() as stream:
        repeats = list(csv.DictReader(stream))
    check(len(repeats) == 47, 'repeat count')
    check({r['file'] for r in repeats} == {p.relative_to(PKG).as_posix() for p in (PKG / 'results').iterdir()}, 'result list')
    for r in repeats:
        data = (PKG / r['file']).read_bytes()
        check(hashlib.sha256(data).hexdigest() == r['sha256_initial'] == r['sha256_repeat'], r['file'])
    s = json.loads((PKG / 'results/pair_summary.json').read_text())['replay']
    check(s['equal'] == s['total'] == 52224, 'PRIMAT replay record')
    print('PASS | ZIP and tree: 374 files | repeat digests: 47 | archived PRIMAT replay: 52224/52224')


if __name__ == '__main__':
    main()
