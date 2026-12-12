"""Reassemble and verify all 128 signal traces, optionally exporting numerical CSVs."""
from hashlib import sha256
from pathlib import Path
import argparse
import json
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'BH1_M1' / 'code'))
from unpack import extract


def assemble(dest):
    meta = json.loads((ROOT / 'provenance.json').read_text())['original_packages']['BH1_M1_traces.zip']
    parts = sorted((ROOT / 'traces').glob('BH1_M1_traces.zip.*'))
    if len(parts) != 18:
        raise ValueError(f'Expected 18 trace parts, found {len(parts)}')
    h = sha256()
    with dest.open('xb') as z:
        for i, part in enumerate(parts, 1):
            if part.name != f'BH1_M1_traces.zip.{i:03d}':
                raise ValueError(f'Unexpected part {part}')
            chunk = part.read_bytes()
            h.update(chunk)
            z.write(chunk)
    if dest.stat().st_size != meta['bytes'] or h.hexdigest() != meta['sha256']:
        raise ValueError('Reassembled archive failed the SHA-256 or byte-count check')
    with zipfile.ZipFile(dest) as z:
        idx = z.read('index.json')
        if idx != (ROOT / 'traces/index.json').read_bytes() or len(json.loads(idx)) != 128:
            raise ValueError('Trace index mismatch')
    print(f'{len(parts)} parts, {meta["bytes"]} bytes, SHA-256 {h.hexdigest()}')


if __name__ == '__main__':
    if not __debug__:
        sys.exit('Run without -O so array checks remain enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive', type=Path, help='New file for the original zip')
    p.add_argument('--export', type=Path, help='New directory for the .signal files')
    p.add_argument('--only', help='Extract one named .signal file')
    a = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = a.archive or Path(tmp) / 'BH1_M1_traces.zip'
        assemble(path)
        extract(path, a.export, a.only)
