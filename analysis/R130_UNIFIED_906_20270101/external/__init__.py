"""Entry for the external R131 readout. Closed dynamics is supplied by the caller."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def stage(destination):
    spec = json.loads((HERE / 'sources.json').read_text(encoding='utf-8'))
    base = Path(os.environ['R131_BASE']).resolve() if os.environ.get('R131_BASE') else HERE.parents[2] / spec['path']
    if not base.is_dir():
        raise FileNotFoundError(f'Provide R131_BASE pointing at {spec["path"]} of {spec["commit"]}')
    for name, expected in spec['files'].items():
        source, target = base / name, destination / name
        raw = source.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError(f'R131 input checksum mismatch: {source}')
        target.parent.mkdir(exist_ok=True, parents=True)
        target.write_bytes(raw)


def run(micro_path, outdir, jobs):
    """Run on a Parts-format micro.csv plus its optional expanded.csv and inert.csv siblings."""
    micro = Path(micro_path).resolve(strict=True)
    destination = Path(outdir).resolve()
    destination.mkdir(parents=True, exist_ok=True)
    jobs = int(jobs)
    if jobs < 1:
        raise ValueError('jobs must be positive')
    env = dict(os.environ, JOBS=str(jobs), OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
               MKL_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1', PYTHONOPTIMIZE='0')
    with tempfile.TemporaryDirectory(prefix='r131_906_') as work:
        path = Path(work)
        stage(path)
        # Keep compiled objects and all writes by the inherited network inside this temporary tree.
        subprocess.run(['sh', 'build.sh'], cwd=path, env=env, check=True)
        subprocess.run([sys.executable, '-B', str(HERE / 'driver.py'), str(micro), str(destination)],
                       cwd=path, env=env, check=True)
    return json.loads((destination / 'bbn_checks.json').read_text(encoding='utf-8'))
