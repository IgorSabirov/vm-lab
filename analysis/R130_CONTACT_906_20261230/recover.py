"""Recreate Memory_906 inputs, checking stored provenance before using any outputs."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys

from validate import BASE, require, verify_one, sha

PY = [sys.executable, '-B']
BRANCH = {1024: 'data', 2048: 'fine'}
ORIGIN = BASE / 'Origin_906'


def generate(tmp, rate, seed, sign):
    sweep = BASE / 'memory' / 'sweep'
    out = tmp / BRANCH[rate]
    subprocess.run([*PY, sweep / 'tree.py', str(seed), str(sign), str(rate), out], check=True)
    subprocess.run([*PY, sweep / 'compare.py', out, str(seed), str(sign)], check=True)


def consume(tmp, name):
    root = BASE / name
    if name == 'Lead_906':
        with (root / 'lag/inputs/sources.csv').open() as f:
            for row in csv.DictReader(f):
                require(sha(tmp / row['source']) == row['sha256'], row['source'])
        subprocess.run([*PY, 'lag/extract.py', tmp, 'lag/inputs'], cwd=root, check=True)
    else:
        folder = root / 'history'
        for line in (folder / 'inputs.sha256').read_text().splitlines():
            archive, rel = line.split()
            if not rel.startswith(('1024/', '2048/')):
                require(sha(folder / rel) == archive, rel)
                continue
            rate, filename = rel.split('/')
            src = tmp / BRANCH[int(rate)] / filename
            result = verify_one(name, 'history/' + rel, src, archive)
            if result:
                print(f'{rel}: numerical match only')
            (folder / rate).mkdir(exist_ok=True)
            shutil.copyfile(src, folder / rel)


def verify_origin():
    # The original verify.py checks SHA-256 of each inherited file before testing
    # empirical results. A different BLAS can change decimal output of tree_*.csv.
    # Keep the archived source list intact. Only a separately verified numerical
    # tree may receive a run-specific digest, and only in a temporary copy.
    sources = json.loads((ORIGIN / 'sources.json').read_text())
    changed = []
    for source in sources:
        for item in source['files']:
            rel = item['path']
            path = ORIGIN / rel
            if sha(path) != item['sha256']:
                require(rel.startswith(('history/1024/tree_', 'history/2048/tree_')), rel)
                result = verify_one('Origin_906', rel, path, item['sha256'])
                changed.append(result)
                item['sha256'] = result['actual_sha256']
    if not changed:
        subprocess.run([*PY, 'verify.py'], cwd=ORIGIN, check=True)
        return
    print('Quantized tree matches, original source hashes differ:', [r['file'] for r in changed])
    with TemporaryDirectory() as tmp:
        copy = Path(tmp) / 'Origin_906'
        shutil.copytree(ORIGIN, copy)
        (copy / 'sources.json').write_text(json.dumps(sources, indent=2) + '\n')
        subprocess.run([*PY, 'verify.py'], cwd=copy, check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('name', choices=['Lead_906', 'Origin_906', 'verify-origin'])
    args = parser.parse_args()
    if args.name == 'verify-origin':
        verify_origin()
    else:
        with TemporaryDirectory() as folder:
            tmp = Path(folder)
            with ThreadPoolExecutor(max_workers=int(os.getenv('JOBS', '3'))) as pool:
                jobs = [pool.submit(generate, tmp, *args)
                        for args in product((2048, 1024), (90600, 90601), (1, -1))]
                for job in jobs:
                    job.result()
            consume(tmp, args.name)
