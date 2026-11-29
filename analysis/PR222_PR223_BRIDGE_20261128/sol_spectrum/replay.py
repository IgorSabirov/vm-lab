"""Replay the reviewed nine code cells from the pinned contribution in a fresh directory."""
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DIGEST = 'cb66f4c6096f3287e0572277ed233a86f83a33891824191e4f070501c7bbf0c3'


def replay():
    data = (HERE/'NEIGHBOR_INPUT.txt').read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError('Input hash mismatch')
    section = data.decode().split('\nКвин\n', 1)[1].split('\n## Вердикт', 1)[0]
    cells = re.findall(r'^(import (?:numpy as np|sympy as sp).*?)^# Result\s*$', section, re.M | re.S)
    assert len(cells) == 9
    snippets = []
    for index, code in enumerate(cells, 1):
        # Preserve notebook state, especially the precision set in cell one.
        snippets.append(f"print('Cell {index}')")
        snippets.append(code.replace("'/tmp/", "'"))
    with tempfile.TemporaryDirectory() as work:
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
        result = subprocess.run([sys.executable, '-'], input='\n'.join(snippets),
                                cwd=work, env=env, capture_output=True, text=True, check=True)
    source_cells = re.split(r'^import (?:numpy as np|sympy as sp)', section, flags=re.M)[1:]
    expected = [block.split('# Result', 1)[1] for block in source_cells]
    observed = re.split(r'^Cell \d+\n', result.stdout, flags=re.M)[1:]
    assert len(observed) == len(expected)
    for number, (actual, reference) in enumerate(zip(observed, expected), 1):
        if actual.split() != reference.split():
            raise AssertionError(f'Printed output differs from reference in cell {number}')
    print(result.stdout, end='')


if __name__ == '__main__':
    replay()
