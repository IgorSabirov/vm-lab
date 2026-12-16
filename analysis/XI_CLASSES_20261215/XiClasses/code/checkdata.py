"""Verify raw CSVs and the losslessly segmented XZ stream for n=8."""
import hashlib
import lzma
import tempfile
from contextlib import contextmanager
from pathlib import Path

root = Path(__file__).resolve().parent.parent / 'data'
xz_sha = '10eff64187aa3bc30ab87bb3da3352cedd9ea61f3bd072d2968230e4cc39c9c9'


def chunks(f):
    return iter(lambda: f.read(1024 * 1024), b'')


@contextmanager
def open_table(name):
    path = root / name
    if name == 'classes_8.csv':
        with tempfile.TemporaryFile() as archive:
            compressed = hashlib.sha256()
            for n in range(11):
                with (root / f'{name}.xz.{n:02d}').open('rb') as part:
                    for buf in chunks(part):
                        compressed.update(buf)
                        archive.write(buf)
            if compressed.hexdigest() != xz_sha:
                raise ValueError('Combined XZ checksum failed')
            archive.seek(0)
            with lzma.open(archive, 'rb') as table:
                yield table
    else:
        with (path.open('rb') if path.exists() else lzma.open(str(path) + '.xz', 'rb')) as table:
            yield table


def main():
    total = 0
    for line in (root / 'plain.sha256').read_text().splitlines():
        digest, name = line.split()
        with open_table(name) as table:
            h = hashlib.sha256()
            for buf in chunks(table):
                h.update(buf)
        if h.hexdigest() != digest:
            raise ValueError(name)
        total += 1
    print(total, 'raw CSV digests checked after decompression.')


if __name__ == '__main__':
    main()
