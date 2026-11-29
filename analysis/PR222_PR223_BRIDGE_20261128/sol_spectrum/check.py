"""Recompute published outputs and report comparison tolerances and file hashes."""
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

import numpy as np
import scipy
import sympy


HERE = Path(__file__).resolve().parent
RTOL = 1e-7
ATOL = 5e-10


def compare(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            compare(actual[key], expected[key])
    elif isinstance(expected, list):
        assert len(expected) == len(actual)
        for current, saved in zip(actual, expected):
            compare(current, saved)
    elif isinstance(expected, float):
        np.testing.assert_allclose(actual, expected, rtol=RTOL, atol=ATOL)
    else:
        assert actual == expected


def main():
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    checks = []
    for script, output in [('replay.py','REPLAY.txt'),('spectrum.py','RESULTS.json'),
                           ('local_port.py','LOCAL.json'),('geometry.py','GEOMETRY.json')]:
        started = time.monotonic()
        completed = subprocess.run([sys.executable, script], cwd=HERE, env=env,
                                   capture_output=True, text=True, check=True)
        saved = (HERE/output).read_bytes()
        if output.endswith('.json'):
            compare(json.loads(completed.stdout), json.loads(saved))
        else:
            assert completed.stdout.split() == saved.decode().split()
        checks.append({'script': script, 'output': output, 'status':'PASS',
                       'elapsed_seconds':round(time.monotonic()-started,3),
                       'checked_output_sha256':hashlib.sha256(saved).hexdigest()})
    print(json.dumps({'status':'PASS', 'scope':'scalar quotient benchmark, donor replay and GR initial jet',
                      'python':platform.python_version(),'numpy':np.__version__, 'scipy':scipy.__version__,
                      'sympy':sympy.__version__, 'json_relative_tolerance': RTOL,
                      'json_absolute_tolerance': ATOL,'checks':checks},indent=2))


if __name__ == '__main__':
    main()
