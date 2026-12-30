"""Compare a clean checkout or a completed run to the four source manifests."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import platform
import re
import sys

BASE = Path(__file__).resolve().parent
EXPECTED = json.loads((BASE / 'expected.json').read_text())
DECIMAL = re.compile(r'[+-]?(?:[0-9]+\.[0-9]*(?:e[+-]?[0-9]+)?|[0-9]+e[+-][0-9]+)\Z')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def data_parts(path):
    """Keep ordered categorical data losslessly, including empty cells and sign labels."""
    import numpy as np
    digest = hashlib.sha256()
    values = []

    def encode(item):
        digest.update(json.dumps(item, separators=(',', ':'), sort_keys=True, allow_nan=False).encode())
        digest.update(b'\n')

    def numerical(x):
        values.append(float(x))
        return None

    if path.suffix == '.npz':
        with np.load(path, allow_pickle=False) as z:
            for key in sorted(z.files):
                data = z[key]
                require(data.dtype == np.dtype('<f8'), f'{path} {key}: expected float64')
                encode((key, data.shape, data.dtype.str))
                values.append(data.ravel())
        return digest, np.concatenate(values)
    if path.suffix == '.csv':
        with path.open(newline='') as f:
            reader = csv.reader(f)
            header = next(reader)
            encode(header)
            for row in reader:
                require(len(row) == len(header), f'{path}: malformed row')
                # free/summarize.py checks each per-run digest against the current NPZ.
                # The independent check below compares the arrays with the archived arrays.
                if 'sha256_xv' in header:
                    row[header.index('sha256_xv')] = '<xv>'
                encode([numerical(s) if DECIMAL.fullmatch(s) else s for s in row])
    elif path.suffix == '.json':
        encode(json.loads(path.read_text(), parse_float=numerical))
    else:
        raise ValueError(path)
    return digest, np.array(values, dtype='<f8')


def signature(path, reference=None):
    """Hash all labels and quantized finite values. Offsets are frozen from originals."""
    import numpy as np
    h, values = data_parts(path)
    if not values.size:
        return None
    require(np.isfinite(values).all(), f'{path}: non-finite value')
    # Units of the original observable. One offset for each successive 512 scalars.
    step = 1e-6
    if path.name in ('linear_steps.csv', 'linear_stats.json', 'forecast.csv', 'kernel.csv'):
        step = 1e-10
    if path.name == 'scale.csv':
        step = 1e-5
    scaled = values / step
    require(np.max(abs(scaled)) < 2**51, f'{path}: overflow')
    blocks = np.pad(scaled, (0, -scaled.size % 512)).reshape(-1, 512)
    if reference is None:
        # Choose bin boundaries away from archived values. Never refit to a rerun.
        frac = blocks % 1
        dist = np.stack([np.min(abs((frac + j/16 + .5) % 1 - .5), axis=1) for j in range(16)])
        offset = ''.join(format(i, 'x') for i in dist.argmax(axis=0))
    else:
        offset = reference['offset']
    shift = np.array([int(c, 16) for c in offset])[:, None] / 16
    require(len(shift) == len(blocks), f'{path}: wrong number of values')
    h.update(str((len(values), step)).encode())
    h.update(np.floor(blocks + shift).astype('<i8').tobytes())
    return {'offset': offset, 'step': step, 'count': int(values.size), 'sha256': h.hexdigest()}


def verify_one(name, rel, path, archived):
    actual = sha(path)
    if actual == archived:
        return None
    reference = EXPECTED['papers'][name]['numerical'].get(rel)
    require(reference is not None, f'{rel}: SHA-256 mismatch')
    require(signature(path, reference) == reference, f'{rel}: mismatched labels or numerical values')
    return dict(file=rel, actual_sha256=actual, archive_sha256=archived,
                step=reference['step'], values=reference['count'])


def validate(name, complete=False, single=None):
    root = BASE / name
    study = EXPECTED['papers'][name]
    for rel, expected in EXPECTED['memory']['files'].items():
        require(sha(BASE / rel) == expected, f'changed Memory source: {rel}')
    index = root / 'SHA256SUMS.json'
    require(sha(index) == study['manifest'], f'{name}: manifest changed')
    manifest = json.loads(index.read_text())['files']
    omitted = set(study['build'])
    require(omitted <= manifest.keys(), f'{name}: incorrect list of generated paths')
    if single:
        require(single in manifest, f'unknown path: {single}')
    mismatches = []
    checked = 0
    for rel, spec in manifest.items():
        if single and single != rel:
            continue
        if not single and not complete and rel in omitted:
            continue
        path = root / rel
        if complete or single:
            result = verify_one(name, rel, path, spec['sha256'])
            if result:
                mismatches.append(result)
        else:
            require(sha(path) == spec['sha256'], f'{name}/{rel}: checkout changed')
        checked += 1
    print(f'{name}: {checked} files checked, {checked-len(mismatches)} byte-exact, '
          f'{len(mismatches)} numerical matches')
    if complete and not single:
        import importlib.metadata as metadata
        report = dict(study=name, archive_sha256=study['archive'], manifest_sha256=study['manifest'],
                      files=checked, rebuilt=len(omitted), exact=checked-len(mismatches),
                      numerical=mismatches, python=sys.version, platform=platform.platform(),
                      packages={k: metadata.version(k) for k in ('lammps','mpich','numpy','scipy')})
        folder = BASE / 'verification'
        folder.mkdir(exist_ok=True)
        (folder / f'{name}.json').write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('name', choices=EXPECTED['papers'])
    parser.add_argument('--complete', action='store_true')
    parser.add_argument('--file')
    args = parser.parse_args()
    validate(args.name, args.complete, args.file)
