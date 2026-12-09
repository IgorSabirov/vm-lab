"""Re-integrate the native and constrained CLASS equations with identical inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

HERE = Path(__file__).resolve().parent


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def execute(name, binary, root, ini):
    out = root / name
    out.mkdir()
    (out / 'output').mkdir()
    (out / 'probe.ini').write_text(ini)
    start = datetime.now(timezone.utc).isoformat()
    t = time.monotonic()
    with (out / 'run.log').open('w') as stream:
        proc = subprocess.run([binary, 'probe.ini'], cwd=out, env={**os.environ, 'OMP_NUM_THREADS':'1'},
                              stdout=stream, stderr=subprocess.STDOUT)
    receipt = dict(name=name, start_utc=start, elapsed_s=time.monotonic()-t, returncode=proc.returncode,
                   binary_sha256=digest(binary), ini_sha256=digest(out/'probe.ini'), log_sha256=digest(out/'run.log'))
    (out/'run.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(name, proc.returncode, flush=True)
    return proc.returncode


def run(task):
    name, binary, case, tol, gauge, root = task
    ini = (HERE / 'inputs' / f'{case}_fine.ini').read_text()
    ini += f'\ntol_perturb_integration = {tol}\ngauge = {gauge}\n'
    return execute(name,binary,root,ini)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native', type=Path)
    parser.add_argument('locked', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--jobs', type=int, default=1)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    tasks = []
    for arm, binary in [('native',args.native), ('locked',args.locked)]:
        for case in ('r01', 'r05', 'r10'):
            for tag, tol in [('std',1e-5), ('tight',2e-6)]:
                tasks.append((f'{arm}_{case}_{tag}', binary.resolve(),case,tol,'synchronous',args.output))
        tasks.append((f'{arm}_r05_newton', binary.resolve(),'r05',2e-6,'newtonian',args.output))
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        status = list(pool.map(run, tasks))
    raise SystemExit(any(status))


if __name__ == '__main__':
    main()
