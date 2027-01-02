"""Independent checks for the passive four-mask reader."""
import itertools
import unittest
from types import SimpleNamespace
import numpy as np
from .readout import MASKS, interaction, lengths, rank, replay, decompose, _batch_lengths
from .wave import _over


class TestReadout(unittest.TestCase):
    def test_external_reconstruction_from_closed_joint(self):
        from .joint import Joint
        for sign in (-1, 1):
            logs, observed = [], []
            for m in MASKS:
                state = Joint(lower="813", links=m, radius=1,
                              k_rq=.33, k_rd=.61, k_qd=.2)
                try:
                    track = []
                    for _ in range(8):
                        state.tick(sign)
                        track.append(state.last_pulse)
                    logs.append(track)
                    observed.append(lengths(state.R).get(4, 0.))
                finally:
                    state.close()
            def data(field):
                return np.array([[entry[field] for entry in track] for track in logs])
            joint = decompose(data("q"), data("g"), sign, k_rq=.33, k_rd=.61)
            for result in (joint["W"], replay(data("theta"), sign)[4]):
                np.testing.assert_allclose(observed, result, atol=1e-12, rtol=0)

    def test_single_and_double_pulse(self):
        # 221/813 with the native internal mask 511, no other pulses.
        x = np.array([0., .18, .8])
        y = np.array([.56, 1., .42])
        angles = np.zeros((3, 8))
        angles[:, 0], angles[:, -1] = x, y
        back = (312 + 8*np.cos(x) + 56*(1-np.cos(x))*np.cos(y)) / 1024
        forward = (7 + 3*np.cos(x)) / 64
        for sign, target in [(-1, back), (1, forward)]:
            p = replay(angles, sign)
            np.testing.assert_allclose(p[4], target, atol=1e-12, rtol=0)
            np.testing.assert_allclose(p[3], 1 - target, atol=1e-12, rtol=0)
            self.assertAlmostEqual(replay(angles[1], sign)[4], target[1], delta=1e-12)

    def test_oscillator_interference_is_per_row_and_sector(self):
        # A non-real overlap checks conjugation. Distinct mechanical states
        # at the same address have zero cross term.
        f, h = .2 + .3j, .7 - .9j
        a = np.array([.2j, .31])
        b = np.array([.23, .42j])
        u = np.array([.3, .1])
        mass = abs(a)**2 + abs(b)**2 + 2*(a.conj()*b*_over(f, h)).real + abs(u)**2
        z = {(b'abc', b'0', b'1', 0, f): a,
             (b'abc', b'0', b'1', 0, h): b,
             (b'abc', b'0', b'1', 1, f): u,
             (b'abcd', b'0', b'1', 0, h): np.sqrt(1 - mass)}
        np.testing.assert_allclose(_batch_lengths(z, (2,))[3], mass, atol=1e-14)
        for i in (0, 1):
            scalar = SimpleNamespace(z={k: v[i] for k, v in z.items()})
            self.assertAlmostEqual(lengths(scalar)[3], mass[i], delta=1e-14)
        tensor = SimpleNamespace(z={k: v/np.sqrt(2) for k, v in z.items()})
        self.assertAlmostEqual(lengths(tensor)[3], mass.mean(), delta=1e-14)

    def test_decomposition(self):
        self.assertEqual(MASKS, (10, 15, 58, 63))
        rng = np.random.default_rng(20270102)
        q, g = rng.random((2, 3, 4, 8))
        q[0, 3] = q[0, 1] + q[0, 2] - q[0, 0]
        g[1, 3] = g[1, 1] + g[1, 2] - g[1, 0]
        for s in (-1, 1):
            y = decompose(q, g, s, k_rq=.25, k_rd=.75)
            target = replay(.25*q + .75*g, s)[4]
            np.testing.assert_allclose(y["W"], target, atol=1e-12, rtol=0)
            np.testing.assert_allclose(y["I"], target @ [1, -1, -1, 1], atol=1e-12, rtol=0)
            np.testing.assert_allclose(y["I"], y["read"]+y["via_Q"]+y["via_D"], atol=1e-12)
            self.assertAlmostEqual(y["via_Q"][0], 0, delta=1e-12)
            self.assertAlmostEqual(y["via_D"][1], 0, delta=1e-12)
            one = decompose(q[2], g[2], s, k_rq=.25, k_rd=.75)
            for name in y:
                np.testing.assert_allclose(one[name], y[name][2], atol=1e-12, rtol=0)
            self.assertEqual(decompose(q[0], g[0], s, length=2)["I"], 0)

    def test_rank(self):
        words = ["".join(w) for w in itertools.combinations("1234567", 3)]
        values = {w: 1. if "5" not in w else -1. for w in words}
        self.assertEqual(rank(values, site=4)["pairs"], 300)
        self.assertEqual(rank(values)["status"], "overlap")
        self.assertEqual(rank({k: -v for k, v in values.items()}, 4)["status"], "occupied_above")
        values['125'] = 1 - 1e-11
        result = rank(values, 4)
        self.assertEqual((result["status"], result["ties"]), ("ties", 20))

    def test_invalid_inputs(self):
        self.assertEqual(replay([], -1), {3: 1.})
        for func, args in [(replay, ([0], 0)), (replay, ([float('nan')], 1)),
                           (interaction, ([1, 2, 3],)), (rank, ({"246": 1},)),
                           (rank, ({"246": 1, "135": 2}, 7)),
                           (decompose, ([[0]] * 3, [[1]] * 3, -1))]:
            with self.assertRaises(ValueError):
                func(*args)
