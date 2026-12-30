"""Materialize exactly the compact inputs of the original Actions job."""
import argparse
import json
from pathlib import Path
import shutil
from validate import BASE, EXPECTED, require, sha, validate


def copy(root, target, rel):
    dest = target / rel
    require(not dest.exists(), f'Unexpected existing file {dest}')
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(root / rel, dest)


def prepare(name, work):
    validate(name)
    root = BASE / name
    index = json.loads((root / 'SHA256SUMS.json').read_text())['files']
    build = set(EXPECTED['papers'][name]['build'])
    present = {rel for rel in build if (root / rel).is_file()}
    require(not present or present == build, f'{name}: incomplete reference data')
    for rel in present:
        require(sha(root / rel) == index[rel]['sha256'], f'{name}: changed reference {rel}')
    for rel in ['expected.json', 'validate.py', 'recover.py', *EXPECTED['memory']['files']]:
        copy(BASE, work, rel)
    dest = work / name
    copy(root, dest, 'SHA256SUMS.json')
    for rel in sorted(index.keys() - build):
        copy(root, dest, rel)
    print(name, 'reference files checked:', len(index) - len(build) + len(present))
    print(name, 'files absent at launch:', len(build))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('name', choices=EXPECTED['papers'])
    parser.add_argument('work', type=Path)
    args = parser.parse_args()
    prepare(args.name, args.work)
