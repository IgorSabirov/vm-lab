"""Reassemble the byte-exact ADD_FG raw archive without overwriting existing files."""
import argparse
import hashlib
from pathlib import Path
import tempfile
import os

BASE = Path(__file__).resolve().parent
SIZE = 109072577
SHA = '3cb888270182bf7e49bb3c7bd2d237b580a5b6dbb4f4fac5601134d3960d60da'

def restore(out):
    if out.exists():
        with out.open('rb') as f:
            if out.stat().st_size == SIZE and hashlib.file_digest(f, 'sha256').hexdigest() == SHA:
                print('Already verified', out)
                return
        raise FileExistsError(f'Refusing to replace {out}')
    lines = (BASE / 'parts.sha256').read_text(encoding='ascii').splitlines()
    if len(lines) != 152:
        raise ValueError('Unexpected number of archive fragments')
    out.parent.mkdir(parents=True, exist_ok=True)
    full = hashlib.sha256()
    with tempfile.TemporaryDirectory(dir=out.parent) as td:
        tmp = Path(td) / 'raw'
        with tmp.open('wb') as stream:
            for index, line in enumerate(lines):
                sha, name = line.split()
                if name != f'packed/ADD_FG_raw.tar.zst.{index:03d}':
                    raise ValueError(f'Unexpected fragment {name}')
                buf = (BASE / name).read_bytes()
                if hashlib.sha256(buf).hexdigest() != sha:
                    raise ValueError(f'Bad SHA-256 for {name}')
                stream.write(buf)
                full.update(buf)
        if tmp.stat().st_size != SIZE or full.hexdigest() != SHA:
            raise ValueError('Archive size or SHA-256 mismatch')
        os.link(tmp, out)
    print('Verified', SHA, out)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path, help='path to the reassembled .tar.zst')
    restore(parser.parse_args().output)
