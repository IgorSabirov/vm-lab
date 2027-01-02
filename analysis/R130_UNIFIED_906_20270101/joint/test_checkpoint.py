"""Fresh-process restart, inverse dynamics and checkpoint rejection tests."""
from contextlib import closing
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from .checkpoint import Joint, load, save
from .return_metric import measure


def return_errors(path):
    state, params, step = load(path)
    with closing(state), closing(Joint(**params)) as origin:
        count = len(state.R.z)
        for _ in range(abs(step)):
            state.tick(-1 if step > 0 else 1)
        result = measure(state.R, 1)
        result.update(q=float(np.linalg.norm(state.psi - origin.psi)),
                      x=float(np.max(abs(state.D[0] - origin.D[0]))),
                      v=float(np.max(abs(state.D[1] - origin.D[1]))),
                      norm=abs(state.R.observe()['ring_norm'] - 1))
        print(json.dumps(dict(step=step, terms=count, errors=result), allow_nan=False))


class Checkpoint(unittest.TestCase):
    def test_return_in_new_process(self):
        params = dict(upper='10020000', lower='FFFFFFFF', links=63)
        self._round_trip(params,9)

    def test_return_at_reading(self):
        params = dict(upper='221', lower='813', links=63, word='246')
        self._round_trip(params,8)

    def _round_trip(self,params,distance):
        with tempfile.TemporaryDirectory() as work:
            for s in (-1, 1):
                path = Path(work) / f'{s}.npz'
                with closing(Joint(**params)) as m:
                    for _ in range(distance):
                        m.tick(s)
                    save(m, path, params, s*distance)
                record = subprocess.check_output(
                    [sys.executable, '-m', __package__ + '.test_checkpoint', str(path)],
                    cwd=Path(__file__).resolve().parents[3], text=True)
                result = json.loads(record)
                self.assertEqual(result['step'], s*distance)
                self.assertLess(max(result['errors'].values()), 1e-9, record)
                print(record.strip(), flush=True)

    def test_continuation(self):
        for tensor in (False, True):
            params = dict(lower='813', tensor=tensor, radius=1, reverse_d=True,
                          k_rq=.25, k_rd=.375, k_qd=.5, site=2)
            with tempfile.TemporaryDirectory() as work, closing(Joint(**params)) as m:
                path = Path(work) / 'frame.npz'
                for _ in range(3):
                    m.tick(1)
                save(m, path, params, 3)
                resumed, options, t = load(path)
                with closing(resumed):
                    self.assertEqual((options, t), (params, 3))
                    self.assertEqual(m.last_pulse, resumed.last_pulse)
                    # No observation, including the last pulse, feeds into a tick.
                    resumed.last_pulse = None
                    for state in (m, resumed):
                        state.tick(1)
                    self.assertEqual(m.R.z.keys(), resumed.R.z.keys())
                    for key in m.R.z:
                        np.testing.assert_array_equal(m.R.z[key], resumed.R.z[key])
                    np.testing.assert_array_equal(m.D, resumed.D)
                    np.testing.assert_array_equal(m.psi, resumed.psi)

    def test_invalid_frame(self):
        with tempfile.TemporaryDirectory() as work, closing(Joint()) as m:
            path = Path(work) / 'm.npz'
            for bad in (dict(links=0), dict(k_rd=.3), dict(growth='open')):
                with self.assertRaises(ValueError):
                    save(m, path, bad, 0)
            save(m, path, {}, 0)
            with self.assertRaises(FileExistsError):
                save(m, path, {}, 0)
            with np.load(path, allow_pickle=False) as archive:
                a = dict(archive)
            a['sectors'][0, 0, 0, 0] += 2.**-47
            np.savez(path, **a)
            with self.assertRaises(ValueError):
                load(path)


if __name__ == '__main__':
    return_errors(sys.argv[1])
