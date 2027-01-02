"""Independent pair strengths, physical preparation and passive pulse records."""
import json
import unittest
from contextlib import closing
from itertools import product

import numpy as np

from .joint import Joint
from .return_metric import measure


class Couplings(unittest.TestCase):
    def assert_same(self, a, b):
        self.assertEqual(a.R.z.keys(), b.R.z.keys())
        for key in a.R.z:
            np.testing.assert_array_equal(a.R.z[key], b.R.z[key])
        np.testing.assert_array_equal(a.psi, b.psi)
        if a.open:
            self.assertEqual(a.D.digest(), b.D.digest())
            self.assertEqual(a.last, b.last)
        else:
            for x, y in zip(a.D, b.D):
                np.testing.assert_array_equal(x, y)

    def test_pair_zero_is_pair_cut(self):
        for growth, sign in product(('closed', 'open'), (1,-1)):
            for cut, gains in ((3, dict(k_rq=0)), (12, dict(k_rd=0)),
                               (48, dict(k_qd=0)), (63, dict(k_rq=0, k_rd=0, k_qd=0))):
                kw=dict(growth=growth, radius=1, packets=2)
                with self.subTest(growth=growth, sign=sign, cut=cut), \
                     closing(Joint(**kw, **gains)) as a, \
                     closing(Joint(**kw, links=63-cut)) as b:
                    for _ in range(2):
                        a.tick(sign)
                        b.tick(sign)
                        self.assert_same(a, b)

    def test_legacy_and_passive_log(self):
        for growth, sign in product(('closed','open'), (1,-1)):
            kw=dict(growth=growth, k=.37, site=2, packets=2, radius=1)
            qd=1. if growth=='open' else .37
            with closing(Joint(**kw)) as a, \
                 closing(Joint(**kw, feed_site=2, k_rq=.37, k_rd=.37, k_qd=qd)) as b:
                self.assertIsNone(a.last_pulse)
                for _ in range(2):
                    a.tick(sign)
                    b.tick(sign)
                    self.assert_same(a,b)
                    self.assertEqual(a.last_pulse, b.last_pulse)
                    r=a.last_pulse
                    self.assertEqual(r['sign'], sign)
                    self.assertEqual(r['k_qd'],qd)
                    self.assertEqual(r['theta'], .37*(r['q']+r['g']))
                    self.assertEqual(r['r'] is None, a.open)
                    json.dumps(r,allow_nan=False)
                    r.clear()  # State transitions must not depend on diagnostic records.

    def test_feed_profile_address(self):
        opts=dict(growth='open', k_rd=.75, k_qd=0., feed_site=6, packets=2, radius=1)
        with closing(Joint(**opts, site=1)) as a, closing(Joint(**opts, site=5)) as b:
            a.tick(-1)
            b.tick(-1)
            self.assertEqual(a.D.digest(), b.D.digest())
            self.assertEqual(a.last_pulse['g'], b.last_pulse['g'])
            for j in (a,b):
                self.assertEqual(j.last_pulse['site'], j.site)
                self.assertEqual(j.last_pulse['feed_site'], 6)
                load=sum(float(v@j.Q.C[6]) for _,_,v in j.pulse_log)/2
                self.assertEqual(j.last_pulse['g'], load)
                self.assertEqual(j.last_pulse['theta'], .75*load+.5*j.last_pulse['q'])

    def test_closed_kick(self):
        with closing(Joint(k_rq=.31,k_rd=.24,k_qd=-.43,radius=1,word='123')) as j:
            x,v=j.D
            i,l=j.pair
            before=v.copy()
            p=j.R.port()
            r=np.linalg.norm(x[i]-x[l])
            g=np.exp(-.5*(r-1.12)**2)
            j._pulse(1)
            self.assertEqual(j.last_pulse['q'], 1.)
            self.assertAlmostEqual(j.last_pulse['theta'], .31+.24*g)
            np.testing.assert_allclose(v[i]-before[i],(.24*p-.43)*(r-1.12)*g*(x[i]-x[l])/r,
                                       rtol=0,atol=1e-14)
            np.testing.assert_allclose(v[l]-before[l],before[i]-v[i],rtol=0,atol=1e-14)
            np.testing.assert_allclose(j.psi,j.Q.initial('123')*np.exp(-1j*(.31*p-.43*g)),
                                       rtol=0,atol=1e-14)

    def test_signed_gains_reverse(self):
        for tensor, sign in product((False,True),(-1,1)):
            kw=dict(k_rq=-.4,k_rd=.23,k_qd=.61,radius=1,packets=2,tensor=tensor)
            with closing(Joint(**kw,reverse_d=True)) as a, closing(Joint(**kw)) as b:
                np.testing.assert_array_equal(a.D[0], b.D[0])
                np.testing.assert_array_equal(a.D[1],-b.D[1])
                original=[z.copy() for z in a.D]
                for s in (sign, sign, -sign, -sign):
                    a.tick(s)
                    r=a.last_pulse
                    if tensor:
                        self.assertIsNone(r['theta'])
                        self.assertAlmostEqual(r['theta_empty'], .23*r['g'])
                        self.assertAlmostEqual(r['theta_occupied'], .23*r['g']-.4)
                    else:
                        self.assertAlmostEqual(r['theta'], .23*r['g']-.4*r['q'])
                for z,w in zip(a.D,original):
                    np.testing.assert_allclose(z,w,rtol=0,atol=1e-10)
                np.testing.assert_allclose(a.psi,b.psi,rtol=0,atol=1e-10)
                self.assertLess(measure(a.R,b.psi if tensor else 1.)['ket_bound'],1e-9)

    def test_invalid_controls(self):
        for kw in (dict(growth='open',reverse_d=True), dict(reverse_d='no'),
                   dict(feed_site=-1), dict(feed_site=7), dict(feed_site=.5),
                   dict(k_rd=float('inf')), dict(k_rq=float('nan')), dict(k_qd=-float('inf'))):
            with self.assertRaises(ValueError):
                Joint(**kw)
