"""Checks of the finite Q7 projection, independent of the contact experiment."""
import hashlib
import json
from pathlib import Path
import unittest

import numpy as np
from .q7 import Q7

HERE = Path(__file__).parent
REF = json.loads((HERE / 'q7_reference.json').read_text(encoding="utf-8"))


class TestQ7(unittest.TestCase):
    def test_exact_input(self):
        self.assertEqual(hashlib.sha256((HERE / 'q7_engine.hpp').read_bytes()).hexdigest(),
                         'e0b3aa2682980c47155e42b26715163c068f7518bbdddecff2d49b0ea37df156')

    def test_phase_on_both_rays(self):
        ref = REF['phase_3']
        q = Q7(ref['radius'])
        col = np.array(ref['column']) @ np.array([1.,1j])
        k = q.words.index(ref['word'])
        for s in (-1, 1):
            v = q.evolve(q.initial(ref['word']), s*ref['time'])
            x = v.reshape(-1,35)
            np.testing.assert_allclose(q.marginals(v), ref['probs'], atol=1e-13, rtol=0.)
            np.testing.assert_allclose(x.T @ x[:,k].conj(), col if s==1 else col.conj(),
                                       atol=1e-13, rtol=0.)
            # Independent Q7_Transfer model.py, Chain(3,.5).inspect at ±1/8.
            self.assertAlmostEqual(q.elastic(v), .02302742253609522, delta=1e-13)

    def test_druse_original_and_reversal(self):
        ref = REF['druse_1119']
        q = Q7(ref['radius'])
        x = q.initial(ref['word'])
        y = x.copy()
        for load, coords, edge in zip(ref['load'], ref['q'], ref['edge'], strict=True):
            np.testing.assert_allclose(q.q(y), coords, atol=1e-13, rtol=0.)
            y = q.evolve(y, 1/80, load)
            self.assertAlmostEqual(q.edge(y), edge, delta=1e-13)
        for load in reversed(ref['load']):
            y = q.evolve(y, -1/80, load)
        np.testing.assert_allclose(y, x, atol=1e-13, rtol=0.)

    def test_vacuum_projection(self):
        q = Q7(0)
        x = q.initial('357')
        # In R=0 only nearest-neighbour hopping remains.
        h = np.zeros((35,35))
        for k,w in enumerate(q.words):
            sites = set(map(int,w))
            for i in sites:
                for j in (i%7+1,(i-2)%7+1):
                    if j not in sites:
                        u = ''.join(map(str,sorted((sites-{i})|{j})))
                        h[q.words.index(u),k] = 1.
        val, basis = np.linalg.eigh(h)
        for dt in (-.125, .125):
            z = basis @ (np.exp(-1j*dt*val)*(basis.T@x))
            v = q.evolve(x, dt, np.arange(6))
            np.testing.assert_allclose(v,z,atol=1e-13,rtol=0.)
            np.testing.assert_array_equal(q.q(v), np.zeros(6))
            self.assertEqual(q.elastic(v), 0.)

    def test_all_words_and_zero_rows(self):
        q = Q7(1)
        ini = np.stack([q.initial(w) for w in q.words]+[np.zeros(q.dim)])
        self.assertEqual(ini.shape, (36,595))
        np.testing.assert_array_equal(q.n.sum(axis=0), np.full(q.dim,3))
        np.testing.assert_allclose(q.C.sum(axis=0), np.zeros(6), atol=1e-14)
        f = np.linspace(-.2,.2,6)
        for dt in (-.0125, .0125):
            y = q.evolve(ini, dt, f)
            np.testing.assert_allclose(y @ y.conj().T, np.diag([1.]*35+[0.]), atol=1e-13, rtol=0.)
            x = q.evolve(y, -dt, np.tile(f, (36,1)))
            np.testing.assert_allclose(x, ini, atol=1e-13, rtol=0.)
            for i in range(7):
                z = q.phase(y,i,np.arange(36)/17.)
                z = q.phase(z,i,-np.arange(36)/17.)
                np.testing.assert_allclose(z,y,atol=1e-13,rtol=0.)
            for key, value in q.observe(y*.5).items():
                np.testing.assert_allclose(value, sum(q.observe(v)[key] for v in y)*.25,
                                           atol=1e-13,rtol=0.)


if __name__ == '__main__':
    unittest.main()
