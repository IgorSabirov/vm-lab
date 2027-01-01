"""Small integration and regression tests, run on the unpacked kit."""
import unittest
from . import verify
from .joint import Joint, trajectory
from .. import kernel


class TestJoint(unittest.TestCase):
    def test_disconnected_ring(self):
        for s in (1,-1):
            a=kernel.run("221","328",s,4)
            b=trajectory(s,4,links=0,radius=1)
            for x,y in zip(a,b,strict=True):
                for name in ("length","rad"):
                    self.assertAlmostEqual(x[name],y[name],delta=1e-10)

    def test_echo(self):
        for s in (1,-1):
            for tensor in (False,True):
                self.assertLess(verify.echo(s,3,tensor=tensor,radius=1)["max_error"],1e-8)

    def test_observer(self):
        for g in ("open","closed"):
            for s in (1,-1):
                self.assertTrue(verify.blind(g,s))

    def test_invalid_direction(self):
        with self.assertRaises(ValueError):
            Joint(growth="open",echo=True)
        with self.assertRaises(ValueError):
            Joint(tensor=True,links=1)

    def test_controlled_open_feed(self):
        def read(word,links):
            return list(trajectory(1,3,growth='open',word=word,links=links,radius=1))[-1]
        a=read('246',0)
        b=read('357',0)
        self.assertEqual(a['shape'],b['shape'])
        self.assertEqual(a['packet'],24)
        self.assertNotEqual(a['shape'],read('246',63)['shape'])

    def test_isolated_path(self):
        for s,change in ((1,25),(-1,19)):
            def endpoint(word,mask):
                return list(trajectory(s,9,growth='open',word=word,links=mask))[-1]
            for mask in (2,4,6,16):
                x,y=endpoint('246',mask),endpoint('135',mask)
                self.assertEqual(y['shape']!=x['shape'],mask==6)
                self.assertEqual(y['mass']-x['mass'],change if mask==6 else 0)
