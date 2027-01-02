"""Small known games for the post-processing step, including a 12-way term."""
from pathlib import Path
import tempfile
import csv
import gzip
import unittest
try:
    from . import decompose
except ImportError:
    import decompose


class TestDecompose(unittest.TestCase):
    def make(self, d):
        with (d/'rays.csv').open('w',newline='') as f:
            w = csv.writer(f)
            w.writerow((*decompose.KEY, 'factor','length','mass','unused'))
            for panel,n in [('direct',6),('pairs',3),('bands',3),('cube',12)]:
                for i in reversed(range(1<<n)):
                    # h0=2, h1=3, h2=-2, h3=6, h5=-1, h_full=4
                    x = (2+3*bool(i&1)-2*bool(i&2)+6*((i&3)==3)
                         -int((i&5)==5)+4*(i==(1<<n)-1))
                    w.writerow((panel,'sample','open',-1,4,i,x,0 if i else '',991))
            w.writerow(('other','sample','open',1,4,0,1,7,0))

    def test_exact(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            self.make(d)
            sums = decompose.run(d)
            self.assertEqual(sums['groups'],5)
            self.assertEqual(sums['games'],5)
            self.assertEqual(sums['mobius_rows'],4184)
            self.assertLess(max(sums['max_abs'].values()),1e-14)
            with gzip.open(d/'mobius.csv.gz','rt') as f:
                rows=list(csv.DictReader(f))
            self.assertTrue(all(not r['mass'] for r in rows))
            for panel,n in [('direct',6), ('pairs',3), ('bands',3), ('cube',12)]:
                coeffs={int(r['factor']):float(r['length']) for r in rows
                        if r['panel']==panel and float(r['length'])!=0}
                self.assertEqual(coeffs,{0:2,1:3,2:-2,3:6,5:-1,(1<<n)-1:4})
            pairs = [float(r['length']) for r in rows if r['panel']=='direct_pairs']
            self.assertEqual(pairs,[2,7,0,-1,0,0,0,4])
            with (d/'shapley.csv').open() as f:
                roles={(r['panel'],r['player']):r for r in csv.DictReader(f)}
            self.assertAlmostEqual(float(roles['cube','V']['phi']),3+3-.5+4/12)
            self.assertEqual(float(roles['direct','RQ']['alone']),3.)
            self.assertEqual(float(roles['direct','RQ']['last']),12.)
            self.assertAlmostEqual(float(roles['direct_pairs','A']['phi']),7-.5+4/3)
            with (d/'orders.csv').open() as f:
                for r in csv.DictReader(f):
                    self.assertEqual(float(r['full']),12.)
                    self.assertEqual(float(r['singles'])+float(r['mixed']),10.)

    def test_incomplete(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            self.make(d)
            path=d/'rays.csv'
            path.write_text(''.join(path.read_text().splitlines(True)[:-2]))
            with self.assertRaises(ValueError):
                decompose.run(d)
            self.assertFalse((d/'mobius.csv.gz').exists())
