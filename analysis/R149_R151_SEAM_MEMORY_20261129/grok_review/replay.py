"""Replay only reviewed, hash-pinned Python bodies. Use the committed R130 code locally."""
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

HERE = Path(__file__).resolve().parent
HASHES = ('c64e76e62eae4df06eac052c11a5d510360f2441dfc90499de784494361e2409',
          '629f2e4afe44a658a7279f431f048173cb0f460177e5a3a5f5ab8722d1856f36')


def read_source(name, digest):
    data = (HERE/'sources'/name).read_bytes()
    assert sha256(data).hexdigest() == digest
    return data.decode().split('\n')


def run(lines, body, output, *, r130=None, recovered=False):
    start, end = body
    code = '\n'.join(lines[start-1:end]) + '\n'
    if r130:
        code = code.replace('"/tmp/r130_reference.py"', repr(str(r130)))
    with TemporaryDirectory() as cwd:
        proc = subprocess.run([sys.executable, '-I', '-c', code], cwd=cwd, capture_output=True,
                              text=True, timeout=180, check=True)
    expected = '\n'.join(lines[output[0]-1:output[1]]).strip().removeprefix('PY')
    stdout = proc.stdout.strip()
    differences = []
    if recovered:
        printed, obtained = expected.split('\n'), stdout.split('\n')
        for i, line in enumerate(printed):
            if line == obtained[i]:
                continue
            old, new = line.split(), obtained[i].split()
            assert old[:2] == new[:2] == ['micro', 'loss'] and old[3:] == new[3:] == ['images', '34']
            assert abs(float(old[2]) - float(new[2])) < 1e-13
            differences.append({'line': output[0]+i, 'archived': line, 'obtained': obtained[i]})
        extra = obtained[len(printed):]
        assert extra == ['rot 010111 True det 39200/729', 'rot 00101011 True det 777684765/16777216',
                         'rot 000101 True det 4096/729']
    else:
        assert stdout == expected, (body, stdout, expected)
        extra = []
    return dict(body=body, printed=output, archived_stdout_exact=not differences, differences=differences,
                extra_output=extra, sha256_stdout=sha256(stdout.encode()).hexdigest())


def main():
    a, b = [read_source(f'round{i}.txt', digest) for i, digest in enumerate(HASHES, 1)]
    old = (HERE.parent/'sources/grok_dynamics.txt').read_bytes()
    original = a[2:].copy()
    for line, label in [(889,'Жпт на код Грока:'), (1200,'Жпт на текст Грока:')]:
        assert a[line-1] == label
        original[line-3] = ''
    assert a[:2] == ['Грок',''] and '\n'.join(original).encode() == old
    # The original log prints a placeholder, then two R130 calls. No shell or download is needed.
    operator = HERE.parents[1]/'R141_R148_MODEL/code/r130_reference.py'
    assert sha256(operator.read_bytes()).hexdigest() == 'd46a47443e610ffe42a0160aaae0487e6c0a9be9e6b96bf72ce39962cf7cf9a1'
    cells_a = [run(a, body, out) for body, out in [((4,285),(286,360)), ((363,614),(615,681)),
                                                  ((684,772),(773,807))]]
    cells_b = [run(b,(4,205),(206,247),recovered=True), run(b,(254,295),(296,301)),
               run(b,(305,311),(331,331)), run(b,(317,330),(332,333),r130=operator),
               run(b,(337,353),(354,368),r130=operator)]
    return {'sha256_sources': HASHES, 'round1_equals_prior_after_removing_labels': True,
            'round1': cells_a, 'round2': cells_b, 'round2_original_failure': b[249],
            'R130_sha256': sha256(operator.read_bytes()).hexdigest()}


if __name__ == '__main__':
    print(json.dumps(main(), ensure_ascii=False, indent=2))
