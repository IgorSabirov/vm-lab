"""Check before and after generation without rewriting the scientific manifest."""
import csv
import hashlib
import json
from pathlib import Path
import sys

base = Path(__file__).resolve().parent
mode, name = sys.argv[1:]
if mode not in ('compact', 'complete'):
    raise ValueError(mode)
root = Path(name)
manifest = 'SHA256SUMS.json'
ref = json.loads((root / manifest).read_text())['files']
actual = {p.relative_to(root).as_posix() for p in root.rglob('*') if p.is_file()}
actual.remove(manifest)
with (base / 'generated.tsv').open() as stream:
    missing = {r['path']: (int(r['bytes']), r['sha256']) for r in csv.DictReader(stream, delimiter='\t')}
if len(ref) != 129 or len(missing) != 22 or any(
        val != (ref[f]['size'], ref[f]['sha256']) for f, val in missing.items()):
    raise ValueError('Unexpected recovery index')
needed = set(ref)
if mode == 'compact':
    needed -= set(missing)
    needed = {x for x in needed if not x.startswith('inputs/')}
if actual != needed:
    raise ValueError(('missing', sorted(needed-actual), 'extra', sorted(actual-needed)))
for key in sorted(actual):
    contents = (root/key).read_bytes()
    if (len(contents),hashlib.sha256(contents).hexdigest()) != (ref[key]['size'],ref[key]['sha256']):
        raise ValueError(('mismatch',key))
print(mode, len(actual), 'files matching original SHA-256, plus manifest')
