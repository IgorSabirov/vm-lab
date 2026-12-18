#!/usr/bin/env python3
"""Restore the original ADD_stop directory in a fresh location and verify it."""
from pathlib import Path
import hashlib
import json
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
MANIFEST = 'SHA256SUMS.json'
MANIFEST_SHA256 = 'bc5d3d946619dc0ff77ad1fa8338b91d19724c7bbf1bbc4599787d0aec7d53bb'
FRAMES = 'data/frames.csv.zst'


def restore(destination):
    out = Path(destination).resolve()
    if out == ROOT or ROOT in out.parents:
        raise SystemExit('Choose a new destination outside the published directory.')
    data = (ROOT / MANIFEST).read_bytes()
    if hashlib.sha256(data).hexdigest() != MANIFEST_SHA256:
        raise SystemExit('Original manifest hash mismatch.')
    files = json.loads(data)['files']
    parts = ROOT / (FRAMES + '.parts')
    names = [f'{i:02}' for i in range(5)]
    if sorted(p.name for p in parts.iterdir()) != names:
        raise SystemExit('Expected five frame parts, 00 through 04.')
    out.mkdir(parents=True, exist_ok=False)
    (out / MANIFEST).write_bytes(data)
    for key in sorted(files):
        target = out / key
        target.parent.mkdir(parents=True, exist_ok=True)
        if key == FRAMES:
            with target.open('xb') as dest:
                for name in names:
                    with (parts / name).open('rb') as src:
                        shutil.copyfileobj(src, dest)
        else:
            shutil.copy2(ROOT / key, target)
    subprocess.run([sys.executable, '-B', 'check_manifest.py', 'verify', '.'],
                   cwd=out, check=True)
    print(f'Verified {len(files)+1} files including the original manifest in {out}')


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('Usage: python3 -B restore.py NEW_DIRECTORY')
    restore(sys.argv[1])
