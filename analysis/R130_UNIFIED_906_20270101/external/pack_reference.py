"""Lossless packing of the Parts_906 check data. Not used by run()."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys


def pack(parts, dest):
    spec = json.loads((Path(__file__).parent / 'sources.json').read_text())
    for name, digest in spec['parts'].items():
        if hashlib.sha256((parts / name).read_bytes()).hexdigest() != digest:
            raise ValueError(name)
    dest.mkdir(exist_ok=True, parents=True)
    root = parts / 'results'
    with (root / 'cases.csv').open() as src:
        reader = csv.reader(src)
        header = next(reader)
        matrix = {}
        values = {}
        for row in reader:
            ids = matrix.setdefault(tuple(row[:4]), [-1] * 256)
            m = int(row[4])
            assert ids[m] < 0
            ids[m] = values.setdefault(tuple(row[5:]), len(values))
    with (dest / 'index.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(header[:4] + list(range(256)))
        for key, ids in matrix.items():
            assert min(ids) >= 0
            out.writerow([*key, *ids])
    with (dest / 'vectors.csv').open('w', newline='') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(header[5:])
        out.writerows(values)
    for name in ['yields.csv', 'lower_bbn.csv']:
        shutil.copyfile(root / name, dest / name)


if __name__ == '__main__':
    pack(Path(sys.argv[1]), Path(sys.argv[2]))
