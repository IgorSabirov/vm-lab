"""Integration regressions for the normal constructor and the new projection."""
import unittest
from pathlib import Path
import numpy as np
from .joint import Joint
from .sector import Body, reflect, advance
from .return_metric import measure

class Sectors(unittest.TestCase):
    def test_radius_extension(self):
        p=Path(__file__).parent
        original=(p/'q7_engine.hpp').read_text()
        expected=original.replace('radius>4','radius>6').replace('radius <= 4','radius <= 6')
        self.assertEqual((p/'q7_extended.hpp').read_text(),expected)
        self.assertIn('#include "q7_extended.hpp"',(p/'q7.cpp').read_text())
    def test_content(self):
        b=Body()
        x,v=b.start
        self.assertEqual(0,b.intern(x.copy(),v.copy()))
        z=v.copy();z[0,0]+=2.**-46
        self.assertNotEqual(0,b.intern(x.copy(),z))
    def test_step_and_reflection(self):
        b=Body()
        for s in (-1,1):
            x,v=advance(*b.start,s,b.rate,b.bits)
            u,d=reflect(x,v,True,b.bits)
            w,g=reflect(x,u,True,b.bits)
            self.assertEqual(d,-g)
            self.assertTrue(np.array_equal(w,v))
            for a,c in zip(advance(x,w,-s,b.rate,b.bits),b.start):
                self.assertTrue(np.array_equal(a,c))
    def test_turnaround(self):
        for args,s,n in (((),1,2),(('906','20B'),-1,1)):
            m=Joint(*args)
            try:
                first=m.R.observe();q=m.psi.copy();D=[a.copy() for a in m.D]
                for t in (s,)*n+(-s,)*n:m.tick(t)
                z=m.R.observe()
                for key in ('length','port','rad','c1','c2','c3','ring_norm'):
                    self.assertLess(abs(z[key]-first[key]),1.e-9)
                self.assertLess(np.linalg.norm(q-m.psi),1.e-9)
                for x,y in zip(D,m.D):self.assertLess(abs(x-y).max(),1.e-9)
                r=measure(m.R,1)
                for k in ('lattice_x','lattice_v','ket_bound'):self.assertLess(r[k],1.e-9)
                self.assertEqual(m.R.dead,0.)
            finally:m.close()
